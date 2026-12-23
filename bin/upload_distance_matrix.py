#!/usr/bin/env python3
"""Send the pooled coefficient (the SNP distance matrix) back to a FHIR server.

The matrix goes up as a Binary, with a DocumentReference pointing at it, which
is what the federated global model reads back out.
"""

import argparse
import base64
import json
import os
import sys

from phylo_auth import fhir_headers, request, resolve_token

TAG_SYSTEM = "http://terminology.kemkes.go.id/sp"
TAG_CODE = "tb-distance-matrix"
TAG_DISPLAY = "Genomics Tuberculosis Distance Matrix"


def post(base_url, token, resource_type, resource):
    url = f"{base_url}/{resource_type}"
    print(f"POST {url}", file=sys.stderr)
    status, body = request(url, data=json.dumps(resource).encode("utf-8"),
                           headers=fhir_headers(token, "application/fhir+json"),
                           method="POST")
    if status not in (200, 201):
        raise SystemExit(f"ERROR: {resource_type} upload failed (HTTP {status}): {body[:400]}")
    try:
        return json.loads(body)
    except ValueError:
        raise SystemExit(f"ERROR: {resource_type} response was not JSON: {body[:200]}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", required=True, help="distance_matrix.tsv")
    parser.add_argument("--url", required=True, help="FHIR server base URL")
    parser.add_argument("--auth-base-url", default="", help="OIDC realm URL for the secrets")
    parser.add_argument("--token-file", default="", help="access_token.json fallback")
    parser.add_argument("--description", default="", help="extra text for the DocumentReference")
    parser.add_argument("--out", default="upload_result.json")
    args = parser.parse_args(argv)

    if not os.path.isfile(args.matrix):
        raise SystemExit(f"ERROR: matrix file not found: {args.matrix}")
    base_url = args.url.rstrip("/")
    title = os.path.basename(args.matrix)
    token = resolve_token(args.auth_base_url or None, args.token_file or None)

    with open(args.matrix, "rb") as handle:
        encoded = base64.b64encode(handle.read()).decode("ascii")
    binary = post(base_url, token, "Binary", {
        "resourceType": "Binary",
        "contentType": "text/tab-separated-values",
        "data": encoded,
    })
    binary_id = binary.get("id")
    if not binary_id:
        raise SystemExit(f"ERROR: the server returned no Binary id: {json.dumps(binary)[:300]}")
    binary_url = f"{base_url}/Binary/{binary_id}"
    print(f"Binary created: {binary_url}", file=sys.stderr)

    description = args.description or f"Distance matrix for TB Genomics ({title})"
    document = post(base_url, token, "DocumentReference", {
        "resourceType": "DocumentReference",
        "meta": {"tag": [{"system": TAG_SYSTEM, "code": TAG_CODE, "display": TAG_DISPLAY}]},
        "status": "current",
        "docStatus": "final",
        "description": description,
        "content": [{"attachment": {"contentType": "text/tab-separated-values",
                                    "url": binary_url, "title": title}}],
    })
    print(f"DocumentReference created: {base_url}/DocumentReference/{document.get('id')}",
          file=sys.stderr)

    with open(args.out, "w", encoding="utf-8") as handle:
        json.dump({"binary": {"id": binary_id, "url": binary_url},
                   "document_reference": document}, handle, indent=2)
    print(f"wrote {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
