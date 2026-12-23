#!/usr/bin/env python3
"""Pull TB genomic bundles for phylogeny from a FHIR server.

Finds every patient that has variant Observations (LOINC 69548-6), then writes
one bundle per patient holding that patient's Patient, Observation and
DiagnosticReport resources - the shape parse_fhir_bundle.py reads.
"""

import argparse
import json
import os
import sys
from urllib.parse import urljoin, urlparse

from phylo_auth import fhir_headers, request, resolve_token
from phylo_common import VARIANT_CODE


def next_url(base_url, link):
    if not link:
        return None
    if not link.startswith("http"):
        return urljoin(base_url, link)
    parsed, base = urlparse(link), urlparse(base_url)
    if parsed.netloc != base.netloc:
        # some gateways return their internal host in the next link
        return f"{base_url}/Observation?{parsed.query}"
    return link


def get_json(url, token):
    status, body = request(url, headers=fhir_headers(token))
    if status != 200:
        print(f"  HTTP {status} for {url}", file=sys.stderr)
        return None
    try:
        return json.loads(body)
    except ValueError:
        print(f"  unreadable JSON from {url}", file=sys.stderr)
        return None


def find_patients(base_url, token, since, page_size):
    patients, url = set(), f"{base_url}/Observation?code={VARIANT_CODE}&_count={page_size}&_elements=subject"
    if since:
        url += f"&_lastUpdated=gt{since}"
    pages = 0
    while url:
        data = get_json(url, token)
        if not data:
            break
        pages += 1
        for entry in data.get("entry", []) or []:
            reference = (entry.get("resource", {}).get("subject") or {}).get("reference", "")
            if reference.startswith("Patient/"):
                patients.add(reference.split("/")[-1])
        url = next_url(base_url, next((link["url"] for link in data.get("link", []) or []
                                       if link.get("relation") == "next"), None))
    print(f"found {len(patients)} patients with variant data over {pages} page(s)",
          file=sys.stderr)
    return sorted(patients)


def collect_patient(base_url, token, patient_id, page_size):
    resources = []
    patient = get_json(f"{base_url}/Patient/{patient_id}", token)
    if patient:
        resources.append(patient)
    url = f"{base_url}/Observation?patient={patient_id}&_count={page_size}"
    while url:
        data = get_json(url, token)
        if not data:
            break
        resources.extend(entry["resource"] for entry in data.get("entry", []) or []
                         if entry.get("resource"))
        url = next_url(base_url, next((link["url"] for link in data.get("link", []) or []
                                       if link.get("relation") == "next"), None))
    reports = get_json(f"{base_url}/DiagnosticReport?patient={patient_id}", token)
    if reports:
        resources.extend(entry["resource"] for entry in reports.get("entry", []) or []
                         if entry.get("resource"))
    return resources


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--url", required=True, help="FHIR server base URL")
    parser.add_argument("--auth-base-url", default="", help="OIDC realm URL for the secrets")
    parser.add_argument("--token-file", default="", help="access_token.json fallback")
    parser.add_argument("--since", default="", help="only data updated after YYYY-MM-DD")
    parser.add_argument("--page-size", type=int, default=1000)
    parser.add_argument("--outdir", default="fetched")
    args = parser.parse_args(argv)

    base_url = args.url.rstrip("/")
    token = resolve_token(args.auth_base_url or None, args.token_file or None)
    os.makedirs(args.outdir, exist_ok=True)

    patients = find_patients(base_url, token, args.since, args.page_size)
    if not patients:
        raise SystemExit("ERROR: the server returned no patients with variant observations; "
                         "check --url, the credentials and --since")

    written = 0
    for patient_id in patients:
        resources = collect_patient(base_url, token, patient_id, args.page_size)
        if not any(r.get("resourceType") == "Observation" for r in resources):
            print(f"  {patient_id}: no observations, skipped", file=sys.stderr)
            continue
        bundle = {"resourceType": "Bundle", "type": "collection",
                  "entry": [{"resource": r} for r in resources]}
        path = os.path.join(args.outdir, f"{patient_id}.fhir.json")
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(bundle, handle)
        written += 1
        print(f"  {patient_id}: {len(resources)} resources -> {path}", file=sys.stderr)
    print(f"wrote {written} bundle(s) to {args.outdir}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
