#!/bin/bash
set -euo pipefail

fetch_fhir_bundles.py \
    --url '${params.fhir_server_url}' \
    --auth-base-url '${params.fhir_auth_url ?: ""}' \
    --since '${params.fetch_since ?: ""}' \
    --outdir fetched \
    ${token_arg}

cat <<-END_VERSIONS > versions.yml
"${task.process}":
    python: \$(python3 --version | sed 's/Python //')
END_VERSIONS
