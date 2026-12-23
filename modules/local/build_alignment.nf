process BUILD_ALIGNMENT {
    label 'process_medium'
    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    path variants, stageAs: 'variants/*'
    path fasta

    output:
    path "snp_alignment.fasta", emit: alignment
    path "versions.yml",        emit: versions

    script:
    """
    build_alignment.py \\
        --variants ${variants} \\
        --reference ${fasta}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    printf '>H37Rv\\nAC\\n>STUB1\\nGT\\n' > snp_alignment.fasta
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
