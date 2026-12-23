process SNP_CLUSTERS {
    label 'process_single'
    conda "conda-forge::python=3.12 conda-forge::biopython=1.84"
    container "quay.io/biocontainers/biopython:1.84"

    input:
    path matrix
    path metadata

    output:
    path "snp_clusters.tsv",        emit: clusters
    path "snp_distance_pairs.tsv",  emit: pairs
    path "snp_distance_stats.tsv",  emit: stats
    path "versions.yml",            emit: versions

    script:
    """
    snp_clusters.py \\
        --matrix ${matrix} \\
        --metadata ${metadata} \\
        --snp-threshold ${params.snp_threshold} \\
        --write-pairs ${params.write_pairs} \\
        --max-pairs ${params.max_pairs}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        snp_threshold: ${params.snp_threshold}
    END_VERSIONS
    """

    stub:
    """
    printf 'cluster_id\\tn_samples\\tmax_distance\\tlineages\\tsamples\\ncluster_001\\t2\\t2\\tlineage4\\tH37Rv,STUB1\\n' > snp_clusters.tsv
    printf 'sample_a\\tsample_b\\tsnp_distance\\twithin_threshold\\nH37Rv\\tSTUB1\\t2\\ttrue\\n' > snp_distance_pairs.tsv
    printf 'metric\\tvalue\\nn_samples\\t2\\tn_pairs\\t1\\n' > snp_distance_stats.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
