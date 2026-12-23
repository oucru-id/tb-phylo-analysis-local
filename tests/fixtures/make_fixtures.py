#!/usr/bin/env python3
"""Generate the synthetic test cohort.

Writes a small reference genome and FHIR Genomics bundles in the shape
oucru-id/tb-to-fhir-full produces (Bundle.type = collection, no Patient
resource, gHGVS variants, structured positions, depth and allele fraction,
lineage as Observation 614-8), plus one bundle in the older VCF-style dialect.

The variant sets are fixed in SPECS below, so the expected distance matrix is
computed here by direct character comparison - an implementation independent of
the GEMM path in bin/snp_distance.py - and stored next to the bundles for the
end-to-end check.

    python3 tests/fixtures/make_fixtures.py
"""

import json
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
DATA = os.path.join(REPO, "tests", "data")
REFERENCE_LENGTH = 20000
REFERENCE_NAME = "NC_000962.3"
TIMESTAMP = "2026-01-15T08:00:00+00:00"

# sample -> (role, lineage, resistance, substitutions, other calls)
#   substitutions: position -> which alternate base (0, 1 or 2 of the three
#     bases that are not the reference base there). Two samples with the same
#     number at a position carry the same allele, so that site costs them
#     nothing; different numbers cost 1. An absent position is the reference.
#   other calls: gHGVS strings that must never reach the matrix
SPECS = {
    "SAMPLE01": ("query", "lineage4.8", "MDR-TB",
                 {101: 0, 2002: 0, 3003: 0, 15000: 0},
                 ["g.4004_4021del", "g.5005del", "g.6006_6007insCC"]),
    "SAMPLE02": ("query", "lineage4.8", "MDR-TB",
                 {101: 0, 2002: 0, 3003: 0, 7007: 0},
                 ["g.4004_4021del"]),
    "SAMPLE03": ("query", "lineage2.2.1", "RR-TB",
                 {101: 1, 8008: 0, 9009: 0, 10010: 0, 11011: 0},
                 ["g.12012dup"]),
    "SAMPLE04": ("query", "lineage1.1.2", "No resistance detected",
                 {13013: 0, 14014: 0},
                 []),
    "ANCHOR01": ("anchor", "lineage5.1.1", "Pre-XDR-TB",
                 {101: 0, 16016: 0, 17017: 0, 18018: 0},
                 ["g.19019_19020insGG"]),
    "ANCHOR02": ("anchor", "lineage7", "Drug-resistant",
                 {2002: 0, 16016: 0, 19019: 0},
                 []),
}

# variants dropped by --min-depth 10 / --min-af 0.9 (position, choice, depth, fraction)
FILTERED = {"SAMPLE01": [(301, 0, 4.0, 0.35)]}


def alternate_base(reference, position, choice):
    """The choice-th base that is not the reference base at this position."""
    options = [base for base in "ACGT" if base != reference[position - 1]]
    return options[choice % len(options)]


def reference_sequence():
    rng = random.Random(20260115)
    return "".join(rng.choice("ACGT") for _ in range(REFERENCE_LENGTH))


def coding(system, code, display=None):
    entry = {"system": system, "code": code}
    if display:
        entry["display"] = display
    return entry


def variant_observation(sample, index, position, reference_base, alt, depth=120.0,
                        fraction=1.0, hgvs=None, legacy=False):
    if hgvs is None:
        hgvs = f"{REFERENCE_NAME}:g.{position}{reference_base}>{alt}"
    components = [
        {"code": {"coding": [coding("http://loinc.org", "81290-9", "Genomic DNA change (gHGVS)")]},
         "valueCodeableConcept": {"coding": [coding("http://varnomen.hgvs.org", hgvs, hgvs)]}},
        {"code": {"coding": [coding("http://loinc.org", "82121-5", "Allelic read depth")]},
         "valueQuantity": {"value": depth, "unit": "reads per base pair",
                           "system": "http://unitsofmeasure.org", "code": "[1]"}},
    ]
    if not legacy:
        components.append(
            {"code": {"coding": [coding("http://loinc.org", "81254-5", "Variant exact start-end")]},
             "valueRange": {"low": {"value": position}, "high": {"value": position}}})
        components.append(
            {"code": {"coding": [coding("http://loinc.org", "81258-6",
                                        "Sample variant allelic frequency [NFr]")]},
             "valueQuantity": {"value": fraction, "system": "http://unitsofmeasure.org",
                               "code": "1"}})
    return {
        "resourceType": "Observation",
        "id": f"{sample}-obs-{index}",
        "meta": {"profile": ["http://hl7.org/fhir/uv/genomics-reporting/StructureDefinition/variant"]},
        "status": "final",
        "category": [{"coding": [coding("http://terminology.hl7.org/CodeSystem/observation-category",
                                        "laboratory", "Laboratory")]}],
        "code": {"coding": [coding("http://loinc.org", "69548-6", "Genetic variant assessment")]},
        "valueCodeableConcept": {"coding": [coding("http://loinc.org", "LA9633-4", "Present")],
                                 "text": "Present"},
        "subject": {"reference": f"Patient/{sample}-patient"},
        "effectiveDateTime": TIMESTAMP,
        "component": components,
    }


def other_call_observation(sample, index, hgvs):
    """An indel or duplication: carried in the bundle, never in the matrix."""
    position = int("".join(ch for ch in hgvs.split("g.")[1].split("_")[0] if ch.isdigit()))
    return {
        "resourceType": "Observation",
        "id": f"{sample}-obs-{index}",
        "status": "final",
        "code": {"coding": [coding("http://loinc.org", "69548-6", "Genetic variant assessment")]},
        "subject": {"reference": f"Patient/{sample}-patient"},
        "effectiveDateTime": TIMESTAMP,
        "component": [
            {"code": {"coding": [coding("http://loinc.org", "81290-9", "Genomic DNA change (gHGVS)")]},
             "valueCodeableConcept": {"coding": [coding("http://varnomen.hgvs.org",
                                                        f"{REFERENCE_NAME}:{hgvs}",
                                                        f"{REFERENCE_NAME}:{hgvs}")]}},
            {"code": {"coding": [coding("http://loinc.org", "81254-5", "Variant exact start-end")]},
             "valueRange": {"low": {"value": position}}},
            {"code": {"coding": [coding("http://loinc.org", "82121-5", "Allelic read depth")]},
             "valueQuantity": {"value": 90.0, "system": "http://unitsofmeasure.org", "code": "[1]"}},
        ],
    }


def lineage_observation(sample, lineage):
    return {
        "resourceType": "Observation",
        "id": f"{sample}-lineage",
        "status": "final",
        "code": {"coding": [coding("http://loinc.org", "614-8",
                                   "Mycobacterial strain [Type] in Isolate by Mycobacterial subtyping")]},
        "valueCodeableConcept": {
            "coding": [coding("http://terminology.spheres.id/CodeSystem/mtb-lineage", lineage,
                              f"M. tuberculosis {lineage}")],
            "text": f"Lineage {lineage}"},
        "subject": {"reference": f"Patient/{sample}-patient"},
        "effectiveDateTime": TIMESTAMP,
    }


def region_observation(sample, index, gene):
    return {
        "resourceType": "Observation",
        "id": f"{sample}-region-{gene}",
        "status": "final",
        "code": {"coding": [coding("http://loinc.org", "53041-0", "DNA region of interest panel")],
                 "text": f"Region studied: {gene}"},
        "subject": {"reference": f"Patient/{sample}-patient"},
        "effectiveDateTime": TIMESTAMP,
        "component": [
            {"code": {"coding": [coding("http://loinc.org", "48018-6", "Gene studied [ID]")]},
             "valueCodeableConcept": {"text": gene}}],
    }


def diagnostic_report(sample, lineage, resistance):
    return {
        "resourceType": "DiagnosticReport",
        "id": f"{sample}-genomic-report",
        "status": "final",
        "code": {"coding": [coding("http://loinc.org", "51969-4", "Genetic analysis report")],
                 "text": "TB Genomic Analysis Report"},
        "conclusionCode": [{"text": resistance}, {"text": f"Lineage {lineage}"}],
        "conclusion": f"{resistance}. TB Lineage {lineage} detected. "
                      f"Reference genome: {REFERENCE_NAME}",
        "subject": {"reference": f"Patient/{sample}-patient"},
        "effectiveDateTime": TIMESTAMP,
        "issued": TIMESTAMP,
    }


def build_bundle(sample, reference, legacy=False):
    role, lineage, resistance, substitutions, others = SPECS[sample]
    entries = [diagnostic_report(sample, lineage, resistance), lineage_observation(sample, lineage)]
    index = 0
    for position in sorted(substitutions):
        index += 1
        alt = alternate_base(reference, position, substitutions[position])
        reference_base = reference[position - 1]
        hgvs = None
        if legacy:
            # the older pipeline wrote substitutions the same way, indels VCF-style
            hgvs = f"{REFERENCE_NAME}:g.{position}{reference_base}>{alt}"
        entries.append(variant_observation(sample, index, position, reference_base, alt,
                                           hgvs=hgvs, legacy=legacy))
    for position, choice, depth, fraction in FILTERED.get(sample, []):
        index += 1
        entries.append(variant_observation(
            sample, index, position, reference[position - 1],
            alternate_base(reference, position, choice),
            depth=depth, fraction=fraction, legacy=legacy))
    for hgvs in others:
        index += 1
        if legacy:
            # VCF-style: a deletion as a multi-base reference allele
            start = int("".join(ch for ch in hgvs.split("g.")[1].split("_")[0] if ch.isdigit()))
            reference_allele = reference[start - 1:start + 2]
            hgvs = f"g.{start}{reference_allele}>{reference_allele[0]}"
        entries.append(other_call_observation(sample, index, hgvs))
    for gene_index, gene in enumerate(("rpoB", "katG")):
        entries.append(region_observation(sample, gene_index, gene))
    entries.append({"resourceType": "Device", "id": "tb-mutation-analysis-2-0-1",
                    "status": "active",
                    "deviceName": [{"name": "TBtoFHIR", "type": "manufacturer-name"}],
                    "version": [{"type": {"text": "software-version"}, "value": "2.0.1"}]})
    return {"resourceType": "Bundle", "id": f"{sample}-genomic-bundle",
            "type": "transaction" if legacy else "collection",
            "timestamp": TIMESTAMP,
            "entry": [{"resource": resource} for resource in entries]}, role


def expected_matrix(reference, min_depth=0.0, min_af=0.0):
    """Distances by direct character comparison, as the slow path would count."""
    samples = {"H37Rv": {}}
    for name in sorted(SPECS, key=lambda s: (SPECS[s][0] != "anchor", s)):
        variants = {position: alternate_base(reference, position, choice)
                    for position, choice in SPECS[name][3].items()}
        for position, choice, depth, fraction in FILTERED.get(name, []):
            if depth >= min_depth and fraction >= min_af:
                variants[position] = alternate_base(reference, position, choice)
        samples[name] = variants
    # anchors first, then queries, matching bin/snp_distance.py
    order = ["H37Rv"] + sorted((s for s in SPECS if SPECS[s][0] == "anchor")) + \
            sorted((s for s in SPECS if SPECS[s][0] == "query"))
    rows = []
    for left in order:
        row = []
        for right in order:
            distance = 0
            for position in set(samples[left]) | set(samples[right]):
                a = samples[left].get(position, reference[position - 1])
                b = samples[right].get(position, reference[position - 1])
                if a != b:
                    distance += 1
            row.append(distance)
        rows.append(row)
    return order, rows


def main():
    reference = reference_sequence()
    os.makedirs(os.path.join(DATA, "fhir"), exist_ok=True)
    os.makedirs(os.path.join(DATA, "anchor"), exist_ok=True)

    with open(os.path.join(DATA, "ref_mini.fasta"), "w", encoding="utf-8", newline="\n") as handle:
        handle.write(f">{REFERENCE_NAME} synthetic test reference\n")
        for start in range(0, len(reference), 70):
            handle.write(reference[start:start + 70] + "\n")

    for sample in SPECS:
        bundle, role = build_bundle(sample, reference)
        folder = "anchor" if role == "anchor" else "fhir"
        path = os.path.join(DATA, folder, f"{sample}.genomic.fhir.json")
        with open(path, "w", encoding="utf-8", newline="\n") as handle:
            json.dump(bundle, handle, indent=1, sort_keys=True)
        print("wrote", os.path.relpath(path, REPO))

    # an animal lineage (M. bovis and relatives are reported as La1/La2/La3),
    # for the parser tests only
    animal_bundle, _role = build_bundle("SAMPLE04", reference)
    for entry in animal_bundle["entry"]:
        resource = entry["resource"]
        if resource.get("id", "").endswith("-lineage"):
            resource["valueCodeableConcept"] = {
                "coding": [coding("http://terminology.spheres.id/CodeSystem/mtb-lineage",
                                  "La1.7.1", "M. bovis La1.7.1")],
                "text": "Lineage La1.7.1"}
        if resource.get("resourceType") == "DiagnosticReport":
            resource["conclusionCode"] = [{"text": "No resistance detected"},
                                          {"text": "Lineage La1.7.1"}]
            resource["conclusion"] = "No resistance detected. TB Lineage La1.7.1 detected."
    animal_path = os.path.join(HERE, "ANIMAL01.genomic.fhir.json")
    with open(animal_path, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(animal_bundle, handle, indent=1, sort_keys=True)
    print("wrote", os.path.relpath(animal_path, REPO))

    # the older dialect, for the parser tests only
    legacy_bundle, _role = build_bundle("SAMPLE01", reference, legacy=True)
    legacy_path = os.path.join(HERE, "LEGACY01.merged.fhir.json")
    with open(legacy_path, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(legacy_bundle, handle, indent=1, sort_keys=True)
    print("wrote", os.path.relpath(legacy_path, REPO))

    order, rows = expected_matrix(reference)
    expected = os.path.join(DATA, "expected_distance_matrix.tsv")
    with open(expected, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("snp-dists\t" + "\t".join(order) + "\n")
        for name, row in zip(order, rows):
            handle.write(name + "\t" + "\t".join(str(value) for value in row) + "\n")
    print("wrote", os.path.relpath(expected, REPO))


if __name__ == "__main__":
    main()
