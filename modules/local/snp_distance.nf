process SNP_DISTANCE {
    label 'process_medium'
    conda "conda-forge::python=3.12 conda-forge::biopython=1.84"
    container "quay.io/biocontainers/biopython:1.84"

    input:
    path variants, stageAs: 'variants/*'
    path fasta

    output:
    path "distance_matrix.tsv", emit: matrix
    path "metadata.tsv",        emit: metadata
    path "snp_positions.tsv",   emit: positions
    path "matrix.npy",          emit: npy
    path "matrix.npy.samples",  emit: npy_samples
    path "versions.yml",        emit: versions

    script:
    """
    snp_distance.py \\
        --variants ${variants} \\
        --reference ${fasta} \\
        --spot-check ${params.spot_check_pairs}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        numpy: \$(python3 -c 'import numpy; print(numpy.__version__)')
        reference: ${fasta.name}
    END_VERSIONS
    """

    stub:
    """
    printf 'snp-dists\\tH37Rv\\tSTUB1\\nH37Rv\\t0\\t2\\nSTUB1\\t2\\t0\\n' > distance_matrix.tsv
    printf 'sample_id\\trole\\tlineage\\tlineage_main\\tresistance_profile\\tn_variants\\tn_snv\\tn_skipped\\tn_filtered\\tbundle_type\\tsource_file\\n' > metadata.tsv
    printf 'H37Rv\\treference\\tNA\\tNA\\tReference Genome\\t0\\t0\\t0\\t0\\tNA\\tNA\\n' >> metadata.tsv
    printf 'STUB1\\tquery\\tlineage4\\t4\\tstub\\t2\\t2\\t0\\t0\\tcollection\\tstub.json\\n' >> metadata.tsv
    printf 'position\\treference_base\\talt_alleles\\tn_samples_with_alt\\n1000\\tG\\tA\\t1\\n' > snp_positions.tsv
    python3 -c "import numpy; numpy.save('matrix.npy', numpy.zeros((2, 2), dtype='int32'))" 2>/dev/null || touch matrix.npy
    printf 'H37Rv\\nSTUB1' > matrix.npy.samples
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
