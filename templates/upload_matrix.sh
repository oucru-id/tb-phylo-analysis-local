#!/bin/bash
set -euo pipefail

upload_distance_matrix.py \
    --matrix ${matrix} \
    --url '${params.fhir_server_url}' \
    --auth-base-url '${params.fhir_auth_url ?: ""}' \
    ${token_arg}

cat <<-END_VERSIONS > versions.yml
"${task.process}":
    python: \$(python3 --version | sed 's/Python //')
END_VERSIONS
