// Two variants of the same step: Nextflow fails a run when a declared secret is
// not set, so the token-file fallback cannot live in the same process as the
// secrets. Both share templates/fetch.sh.

process FETCH_FHIR {
    label 'process_single'
    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"
    maxForks 1
    secret 'TBFHIR_CLIENT_ID'
    secret 'TBFHIR_CLIENT_SECRET'

    output:
    path "fetched/*.fhir.json", emit: bundles
    path "versions.yml",        emit: versions

    script:
    token_arg = ''
    template 'fetch.sh'

    stub:
    """
    mkdir -p fetched
    echo '{"resourceType": "Bundle", "type": "collection", "entry": []}' > fetched/STUBFETCH.fhir.json
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}

process FETCH_FHIR_WITH_TOKEN_FILE {
    label 'process_single'
    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"
    maxForks 1

    input:
    path token_file

    output:
    path "fetched/*.fhir.json", emit: bundles
    path "versions.yml",        emit: versions

    script:
    token_arg = "--token-file ${token_file}"
    template 'fetch.sh'

    stub:
    """
    mkdir -p fetched
    echo '{"resourceType": "Bundle", "type": "collection", "entry": []}' > fetched/STUBFETCH.fhir.json
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
