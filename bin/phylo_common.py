
import json
import os
import re

VARIANT_CODE = "69548-6"        # Genetic variant assessment
LINEAGE_CODE = "614-8"          # Mycobacterial strain [Type] in Isolate
REGION_CODE = "53041-0"         # DNA region of interest panel
GHGVS_CODE = "81290-9"          # Genomic DNA change (gHGVS)
POSITION_CODE = "81254-5"       # Variant exact start-end
DEPTH_CODE = "82121-5"          # Allelic read depth
AF_CODE = "81258-6"             # Sample variant allelic frequency [NFr]

REFERENCE_ID = "H37Rv"
SAMPLE_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,39}$")

_HGVS_RE = re.compile(
    r"g\.(?P<start>\d+)(?:_(?P<end>\d+))?"
    r"(?:(?P<ref>[ACGTN]*)>(?P<alt>[ACGTN]+)"
    r"|(?P<op>delins|del|ins|dup|inv)(?P<opseq>[ACGTN]*))$"
)

_LINEAGE_RE = re.compile(r"lineage\s*((?:La)?\d[\d.]*)", re.IGNORECASE)
LINEAGE_SYSTEM = "http://terminology.spheres.id/CodeSystem/mtb-lineage"

BUNDLE_SUFFIXES = (".genomic.fhir.json", ".merged.fhir.json", ".fhir.json", ".json")


def normalise_sample_id(filename):
    name = os.path.basename(str(filename))
    for suffix in BUNDLE_SUFFIXES:
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def check_sample_id(sample_id):
    if not SAMPLE_ID_RE.match(sample_id):
        raise ValueError(
            f"sample id {sample_id!r}: use 1-40 letters, digits, '.', '_' or '-', "
            "starting with a letter or digit"
        )
    return sample_id


def read_bundle(path):
    with open(path, "r", encoding="utf-8") as handle:
        return json.load(handle)


def iter_resources(bundle):
    for entry in bundle.get("entry", []) or []:
        resource = entry.get("resource")
        if isinstance(resource, dict):
            yield resource


def _codes(codeable):
    return [c.get("code") for c in (codeable or {}).get("coding", []) or []]


def has_code(resource, code):
    return code in _codes(resource.get("code"))


def classify_hgvs(hgvs):
    if not hgvs:
        return None, None, None, "unparsed"
    match = _HGVS_RE.search(str(hgvs))
    if not match:
        return None, None, None, "unparsed"
    position = int(match.group("start"))
    op = match.group("op")
    if op:
        return position, None, match.group("opseq") or None, op
    ref = match.group("ref") or ""
    alt = match.group("alt") or ""
    if len(ref) == 1 and len(alt) == 1:
        return position, ref, alt, "snv"
    if len(ref) > len(alt):
        return position, ref, alt, "del"
    if len(alt) > len(ref):
        return position, ref, alt, "ins"
    return position, ref, alt, "mnv"


def _component_value(resource, code):
    for component in resource.get("component", []) or []:
        if code in _codes(component.get("code")):
            return component
    return None


def variant_hgvs(resource):
    component = _component_value(resource, GHGVS_CODE)
    candidates = []
    if component:
        for coding in (component.get("valueCodeableConcept") or {}).get("coding", []) or []:
            if coding.get("code"):
                candidates.append(coding["code"])
    if not candidates:
        for coding in (resource.get("valueCodeableConcept") or {}).get("coding", []) or []:
            code = coding.get("code") or ""
            if "g." in code:
                candidates.append(code)
        for component in resource.get("component", []) or []:
            for coding in (component.get("valueCodeableConcept") or {}).get("coding", []) or []:
                code = coding.get("code") or ""
                if "hgvs" in (coding.get("system") or "") or "g." in code:
                    candidates.append(code)
    for candidate in candidates:
        if "g." in candidate:
            return candidate
    return candidates[0] if candidates else None


def variant_position(resource):
    component = _component_value(resource, POSITION_CODE)
    if not component:
        return None
    value_range = component.get("valueRange") or {}
    low = (value_range.get("low") or {}).get("value")
    if low is not None:
        return int(low)
    if component.get("valueInteger") is not None:
        return int(component["valueInteger"])
    return None


def _quantity(resource, code):
    component = _component_value(resource, code)
    if not component:
        return None
    value = (component.get("valueQuantity") or {}).get("value")
    return None if value is None else float(value)


def variant_depth(resource):
    return _quantity(resource, DEPTH_CODE)


def variant_allele_fraction(resource):
    return _quantity(resource, AF_CODE)


def extract_lineage(bundle):
    for resource in iter_resources(bundle):
        if resource.get("resourceType") != "Observation" or not has_code(resource, LINEAGE_CODE):
            continue
        value = resource.get("valueCodeableConcept") or {}
        for coding in value.get("coding", []) or []:
            code = coding.get("code")
            if not code:
                continue
            if coding.get("system") == LINEAGE_SYSTEM or _is_lineage_code(code):
                return code
        found = _lineage_from_text(value.get("text"))
        if found:
            return found
    return _lineage_from_text(extract_conclusion(bundle))


def _is_lineage_code(code):
    return bool(re.match(r"^(lineage|La)\d", str(code), re.IGNORECASE))


def _lineage_from_text(text):
    """Read a lineage out of 'Lineage lineage4.8' or 'Lineage La1.7.1'."""
    match = _LINEAGE_RE.search(text or "")
    if not match:
        return None
    value = match.group(1)
    return value if value.lower().startswith("la") else "lineage" + value


def lineage_main(lineage):
    if not lineage:
        return None
    animal = re.match(r"^La(\d+)", str(lineage), re.IGNORECASE)
    if animal:
        return "La" + animal.group(1)
    match = re.search(r"(\d+)", str(lineage))
    return match.group(1) if match else None


def extract_conclusion(bundle):
    parts = []
    for resource in iter_resources(bundle):
        if resource.get("resourceType") != "DiagnosticReport":
            continue
        for concept in resource.get("conclusionCode", []) or []:
            if concept.get("text"):
                parts.append(concept["text"])
        if resource.get("conclusion"):
            parts.append(resource["conclusion"])
    seen = set()
    unique = [p for p in parts if not (p in seen or seen.add(p))]
    return "; ".join(unique) if unique else None


def extract_resistance_profile(bundle):
    for resource in iter_resources(bundle):
        if resource.get("resourceType") != "DiagnosticReport":
            continue
        for concept in resource.get("conclusionCode", []) or []:
            text = concept.get("text")
            if text and not _LINEAGE_RE.match(text.strip()):
                return text
    return None


def reference_sequence_id(bundle):
    for resource in iter_resources(bundle):
        if resource.get("resourceType") == "Observation" and has_code(resource, VARIANT_CODE):
            hgvs = variant_hgvs(resource) or ""
            if ":" in hgvs:
                return hgvs.split(":", 1)[0]
            return None
    return None


def parse_bundle(path, role="query", sample_id=None, min_depth=0.0, min_af=0.0):
    bundle = read_bundle(path)
    sample_id = check_sample_id(sample_id or normalise_sample_id(path))

    variants = {}
    counts = {
        "observations": 0, "snv": 0, "del": 0, "ins": 0, "dup": 0, "inv": 0,
        "delins": 0, "mnv": 0, "unparsed": 0, "no_position": 0,
        "filtered_depth": 0, "filtered_af": 0, "duplicate_position": 0,
        "position_mismatch": 0, "regions_studied": 0,
    }

    for resource in iter_resources(bundle):
        if resource.get("resourceType") != "Observation":
            continue
        if has_code(resource, REGION_CODE):
            counts["regions_studied"] += 1
            continue
        if not has_code(resource, VARIANT_CODE):
            continue
        counts["observations"] += 1

        hgvs = variant_hgvs(resource)
        hgvs_position, _ref, alt, kind = classify_hgvs(hgvs)
        if kind != "snv":
            counts[kind if kind in counts else "unparsed"] += 1
            continue

        position = variant_position(resource)
        if position is None:
            position = hgvs_position
        elif hgvs_position is not None and position != hgvs_position:
            counts["position_mismatch"] += 1
        if position is None:
            counts["no_position"] += 1
            continue

        if min_depth:
            depth = variant_depth(resource)
            if depth is not None and depth < min_depth:
                counts["filtered_depth"] += 1
                continue
        if min_af:
            fraction = variant_allele_fraction(resource)
            if fraction is not None and fraction < min_af:
                counts["filtered_af"] += 1
                continue

        key = str(position)
        if key in variants:
            counts["duplicate_position"] += 1
        variants[key] = alt
        counts["snv"] += 1

    lineage = extract_lineage(bundle)
    return {
        "sample_id": sample_id,
        "role": role,
        "source_file": os.path.basename(str(path)),
        "bundle_type": bundle.get("type"),
        "reference_sequence": reference_sequence_id(bundle),
        "lineage": lineage,
        "lineage_main": lineage_main(lineage),
        "resistance_profile": extract_resistance_profile(bundle),
        "conclusion": extract_conclusion(bundle),
        "variants": variants,
        "counts": counts,
    }


METADATA_FIELDS = [
    "sample_id", "role", "lineage", "lineage_main", "resistance_profile",
    "n_variants", "n_snv", "n_skipped", "n_filtered", "bundle_type", "source_file",
]


def metadata_row(parsed):
    counts = parsed["counts"]
    skipped = sum(counts[k] for k in ("del", "ins", "dup", "inv", "delins", "mnv",
                                      "unparsed", "no_position"))
    filtered = counts["filtered_depth"] + counts["filtered_af"]
    return {
        "sample_id": parsed["sample_id"],
        "role": parsed["role"],
        "lineage": parsed["lineage"] or "NA",
        "lineage_main": parsed["lineage_main"] or "NA",
        "resistance_profile": parsed["resistance_profile"] or "NA",
        "n_variants": counts["observations"],
        "n_snv": counts["snv"],
        "n_skipped": skipped,
        "n_filtered": filtered,
        "bundle_type": parsed.get("bundle_type") or "NA",
        "source_file": parsed["source_file"],
    }


def reference_row():
    return {
        "sample_id": REFERENCE_ID, "role": "reference", "lineage": "NA",
        "lineage_main": "NA", "resistance_profile": "Reference Genome",
        "n_variants": 0, "n_snv": 0, "n_skipped": 0, "n_filtered": 0,
        "bundle_type": "NA", "source_file": "NA",
    }


def read_reference(path):
    sequence, header = [], None
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    break
                header = line[1:].split()[0]
            else:
                sequence.append(line)
    return "".join(sequence).upper(), header
