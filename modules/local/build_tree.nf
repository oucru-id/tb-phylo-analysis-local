process BUILD_TREE {
    label 'process_medium'
    conda "conda-forge::python=3.12 conda-forge::biopython=1.84"
    container "quay.io/biocontainers/biopython:1.84"

    input:
    path matrix
    path npy
    path metadata

    output:
    path "phylo_tree.nwk", emit: tree
    path "versions.yml",   emit: versions

    script:
    """
    build_tree.py \\
        --matrix ${matrix} \\
        --npy ${npy} \\
        --metadata ${metadata} \\
        --outgroup '${params.outgroup}' \\
        --threads ${task.cpus}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        biopython: \$(python3 -c 'import Bio; print(Bio.__version__)')
    END_VERSIONS
    """

    stub:
    """
    printf '(H37Rv:1.0,STUB1:1.0);\\n' > phylo_tree.nwk
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
