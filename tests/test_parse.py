"""Reading bundles: ids, variant classification, lineage, filters."""
import json

import pytest

from conftest import DATA, FIXTURES, REFERENCE, load_variants, read_tsv, run_script
from phylo_common import (classify_hgvs, extract_lineage, lineage_main, normalise_sample_id,
                           parse_bundle, read_reference)


@pytest.mark.parametrize("filename,expected", [
    ("ERR3287338.genomic.fhir.json", "ERR3287338"),
    ("ERR1971859.merged.fhir.json", "ERR1971859"),
    ("ERR550756.fhir.json", "ERR550756"),
    ("SRR1167299.json", "SRR1167299"),
    ("/some/path/ERR4872250.genomic.fhir.json", "ERR4872250"),
])
def test_sample_id_drops_the_bundle_suffix(filename, expected):
    assert normalise_sample_id(filename) == expected


@pytest.mark.parametrize("hgvs,expected", [
    ("NC_000962.3:g.371C>T", (371, "C", "T", "snv")),
    ("g.2002A>G", (2002, "A", "G", "snv")),
    # current pipeline, real HGVS
    ("NC_000962.3:g.24699_24716del", (24699, None, None, "del")),
    ("NC_000962.3:g.28367del", (28367, None, None, "del")),
    ("NC_000962.3:g.36470_36471insCC", (36470, None, "CC", "ins")),
    ("NC_000962.3:g.12012dup", (12012, None, None, "dup")),
    # older pipeline, VCF-style alleles
    ("NC_000962.3:g.24698GCCGCGTTGCTCGGGGTAA>G", (24698, "GCCGCGTTGCTCGGGGTAA", "G", "del")),
    ("NC_000962.3:g.30980C>CCGAT", (30980, "C", "CCGAT", "ins")),
    ("NC_000962.3:g.34510CT>C", (34510, "CT", "C", "del")),
    ("nonsense", (None, None, None, "unparsed")),
])
def test_only_single_base_substitutions_are_snvs(hgvs, expected):
    assert classify_hgvs(hgvs) == expected


def test_parse_keeps_substitutions_and_counts_the_rest():
    parsed = parse_bundle(DATA / "fhir" / "SAMPLE01.genomic.fhir.json")
    assert parsed["sample_id"] == "SAMPLE01"
    assert parsed["lineage"] == "lineage4.8"
    assert parsed["lineage_main"] == "4"
    assert parsed["resistance_profile"] == "MDR-TB"
    assert parsed["bundle_type"] == "collection"
    assert sorted(int(key) for key in parsed["variants"]) == [101, 301, 2002, 3003, 15000]
    counts = parsed["counts"]
    assert counts["snv"] == 5
    assert counts["del"] == 2 and counts["ins"] == 1      # the three indel calls
    assert counts["regions_studied"] == 2
    assert counts["duplicate_position"] == 0
    assert counts["position_mismatch"] == 0


def test_alternate_alleles_match_the_reference_fasta():
    reference, name = read_reference(REFERENCE)
    assert name == "NC_000962.3"
    parsed = parse_bundle(DATA / "fhir" / "SAMPLE01.genomic.fhir.json")
    for position, alt in parsed["variants"].items():
        assert alt != reference[int(position) - 1], f"{position} is not a difference"


def test_filters_drop_the_low_depth_variant():
    kept = parse_bundle(DATA / "fhir" / "SAMPLE01.genomic.fhir.json", min_depth=10)
    assert "301" not in kept["variants"]
    assert kept["counts"]["filtered_depth"] == 1
    assert kept["counts"]["snv"] == 4

    by_fraction = parse_bundle(DATA / "fhir" / "SAMPLE01.genomic.fhir.json", min_af=0.9)
    assert "301" not in by_fraction["variants"]
    assert by_fraction["counts"]["filtered_af"] == 1


def test_older_dialect_reads_the_same_substitutions():
    current = parse_bundle(DATA / "fhir" / "SAMPLE01.genomic.fhir.json")
    legacy = parse_bundle(FIXTURES / "LEGACY01.merged.fhir.json")
    assert legacy["bundle_type"] == "transaction"
    assert legacy["variants"] == current["variants"]
    # the VCF-style indels must not become substitutions
    assert legacy["counts"]["snv"] == current["counts"]["snv"]
    assert legacy["counts"]["del"] + legacy["counts"]["ins"] == 3


@pytest.mark.parametrize("lineage,expected", [
    ("lineage4.8", "4"),
    ("lineage1.2.1.2.1", "1"),
    ("La1.7.1", "La1"),      # M. bovis
    ("La2", "La2"),          # M. caprae
    ("La3", "La3"),          # M. orygis
    (None, None),
])
def test_lineage_main_groups_human_and_animal_lineages(lineage, expected):
    assert lineage_main(lineage) == expected


def test_animal_lineage_codes_are_read():
    """M. bovis and relatives come back as La1/La2/La3, not as a missing lineage."""
    parsed = parse_bundle(FIXTURES / "ANIMAL01.genomic.fhir.json")
    assert parsed["lineage"] == "La1.7.1"
    assert parsed["lineage_main"] == "La1"
    assert parsed["resistance_profile"] == "No resistance detected"


def test_lineage_falls_back_to_the_report_text():
    """Older bundles carry the lineage only in the DiagnosticReport conclusion."""
    import json as _json
    bundle = _json.loads((FIXTURES / "ANIMAL01.genomic.fhir.json").read_text(encoding="utf-8"))
    bundle["entry"] = [entry for entry in bundle["entry"]
                       if not entry["resource"].get("id", "").endswith("-lineage")]
    assert extract_lineage(bundle) == "La1.7.1"

    bundle = _json.loads((DATA / "fhir" / "SAMPLE01.genomic.fhir.json").read_text(encoding="utf-8"))
    bundle["entry"] = [entry for entry in bundle["entry"]
                       if not entry["resource"].get("id", "").endswith("-lineage")]
    assert extract_lineage(bundle) == "lineage4.8"


def test_anchor_role_is_recorded(parsed):
    anchor = load_variants(parsed, "ANCHOR01")
    assert anchor["role"] == "anchor"
    assert anchor["lineage"] == "lineage5.1.1"
    assert load_variants(parsed, "SAMPLE01")["role"] == "query"


def test_cli_writes_both_outputs(tmp_path):
    run_script("parse_fhir_bundle.py", "--bundle", DATA / "fhir" / "SAMPLE02.genomic.fhir.json",
               cwd=tmp_path)
    variants = json.loads((tmp_path / "SAMPLE02.variants.json").read_text(encoding="utf-8"))
    assert variants["sample_id"] == "SAMPLE02"
    rows = read_tsv(tmp_path / "SAMPLE02.metadata.tsv")
    assert len(rows) == 1
    assert rows[0]["sample_id"] == "SAMPLE02"
    assert rows[0]["lineage"] == "lineage4.8"
    assert int(rows[0]["n_snv"]) == 4
    assert int(rows[0]["n_skipped"]) == 1


def test_bad_sample_id_is_refused(tmp_path):
    bad = tmp_path / "not a sample!.genomic.fhir.json"
    bad.write_text('{"resourceType": "Bundle", "entry": []}', encoding="utf-8")
    result = run_script("parse_fhir_bundle.py", "--bundle", bad, cwd=tmp_path, check=False)
    assert result.returncode != 0
