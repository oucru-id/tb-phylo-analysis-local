"""The distance matrix must equal a direct character comparison."""
import numpy as np

from conftest import EXPECTED_MATRIX, REFERENCE, read_matrix, read_tsv, run_script


def test_matrix_matches_the_brute_force_fixture(distances):
    expected_names, expected = read_matrix(EXPECTED_MATRIX)
    names, values = read_matrix(distances / "distance_matrix.tsv")
    assert names == expected_names, "sample order must be reference, anchors, queries"
    for name in names:
        assert values[name] == expected[name], f"row {name}"


def test_matrix_is_symmetric_with_a_zero_diagonal(distances):
    names, values = read_matrix(distances / "distance_matrix.tsv")
    matrix = np.array([values[name] for name in names])
    assert np.array_equal(matrix, matrix.T)
    assert (np.diag(matrix) == 0).all()


def test_reference_row_counts_each_sample_substitutions(distances):
    names, values = read_matrix(distances / "distance_matrix.tsv")
    metadata = {row["sample_id"]: row for row in read_tsv(distances / "metadata.tsv")}
    reference_row = dict(zip(names, values["H37Rv"]))
    for name in names:
        if name == "H37Rv":
            continue
        assert reference_row[name] == int(metadata[name]["n_snv"]), name


def test_npy_checkpoint_matches_the_table(distances):
    names, values = read_matrix(distances / "distance_matrix.tsv")
    matrix = np.load(distances / "matrix.npy", allow_pickle=False)
    saved = (distances / "matrix.npy.samples").read_text(encoding="utf-8").split("\n")
    assert saved == names
    assert matrix.dtype == np.int32
    assert np.array_equal(matrix, np.array([values[name] for name in names], dtype=np.int32))


def test_metadata_covers_every_sample_including_the_reference(distances):
    rows = read_tsv(distances / "metadata.tsv")
    roles = {row["sample_id"]: row["role"] for row in rows}
    assert roles["H37Rv"] == "reference"
    assert sum(1 for role in roles.values() if role == "anchor") == 2
    assert sum(1 for role in roles.values() if role == "query") == 4
    assert all(row["lineage"] != "" for row in rows)


def test_positions_table_lists_the_variable_sites(distances):
    rows = read_tsv(distances / "snp_positions.tsv")
    positions = [int(row["position"]) for row in rows]
    assert positions == sorted(positions)
    assert 101 in positions and 15000 in positions
    shared = next(row for row in rows if row["position"] == "101")
    # SAMPLE03 carries a different allele at 101 from the others
    assert len(shared["alt_alleles"].split(",")) == 2
    assert int(shared["n_samples_with_alt"]) == 4


def test_duplicate_sample_ids_are_refused(parsed, tmp_path):
    first = sorted(parsed.glob("*.variants.json"))[0]
    copy = tmp_path / first.name
    copy.write_text(first.read_text(encoding="utf-8"), encoding="utf-8")
    result = run_script("snp_distance.py", "--variants", first, copy,
                        "--reference", REFERENCE, "--spot-check", "0",
                        cwd=tmp_path, check=False)
    assert result.returncode != 0
    assert "more than once" in result.stdout + result.stderr


def test_spot_check_runs_over_every_pair(parsed, tmp_path):
    variants = sorted(str(path) for path in parsed.glob("*.variants.json"))
    result = run_script("snp_distance.py", "--variants", *variants, "--reference", REFERENCE,
                        "--spot-check", "21", cwd=tmp_path)
    assert "spot check: 21 random pairs match" in result.stderr
