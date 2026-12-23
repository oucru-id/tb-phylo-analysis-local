// See modules/local/fetch_fhir.nf for why there are two variants.

process UPLOAD_MATRIX {
    tag "${matrix.name}"
    label 'process_single'
    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"
    maxForks 1
    secret 'TBFHIR_CLIENT_ID'
    secret 'TBFHIR_CLIENT_SECRET'

    input:
    path matrix

    output:
    path "upload_result.json", emit: result
    path "versions.yml",       emit: versions

    script:
    token_arg = ''
    template 'upload_matrix.sh'

    stub:
    """
    echo '{"status": "stub"}' > upload_result.json
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}

process UPLOAD_MATRIX_WITH_TOKEN_FILE {
    tag "${matrix.name}"
    label 'process_single'
    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"
    maxForks 1

    input:
    path matrix
    path token_file

    output:
    path "upload_result.json", emit: result
    path "versions.yml",       emit: versions

    script:
    token_arg = "--token-file ${token_file}"
    template 'upload_matrix.sh'

    stub:
    """
    echo '{"status": "stub"}' > upload_result.json
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
