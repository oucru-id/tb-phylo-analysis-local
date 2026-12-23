process PARSE_FHIR {
    tag "${meta.id}"
    label 'process_single'
    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), path(bundle)

    output:
    tuple val(meta), path("${meta.id}.variants.json"), emit: variants
    tuple val(meta), path("${meta.id}.metadata.tsv"), emit: metadata
    path "versions.yml",                              emit: versions

    script:
    def depth_arg = params.min_variant_depth ? "--min-depth ${params.min_variant_depth}" : ''
    def af_arg = params.min_variant_af ? "--min-af ${params.min_variant_af}" : ''
    """
    parse_fhir_bundle.py \\
        --bundle ${bundle} \\
        --sample-id '${meta.id}' \\
        --role ${meta.role} \\
        ${depth_arg} \\
        ${af_arg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    cat <<-STUB > ${meta.id}.variants.json
    {"sample_id": "${meta.id}", "role": "${meta.role}", "source_file": "${bundle.name}",
     "bundle_type": "collection", "reference_sequence": "NC_000962.3",
     "lineage": "lineage4", "lineage_main": "4", "resistance_profile": "stub",
     "conclusion": "stub", "variants": {"1000": "A", "2000": "C"},
     "counts": {"observations": 2, "snv": 2, "del": 0, "ins": 0, "dup": 0, "inv": 0,
                "delins": 0, "mnv": 0, "unparsed": 0, "no_position": 0,
                "filtered_depth": 0, "filtered_af": 0, "duplicate_position": 0,
                "position_mismatch": 0, "regions_studied": 0}}
    STUB
    printf 'sample_id\\trole\\tlineage\\tlineage_main\\tresistance_profile\\tn_variants\\tn_snv\\tn_skipped\\tn_filtered\\tbundle_type\\tsource_file\\n' > ${meta.id}.metadata.tsv
    printf '${meta.id}\\t${meta.role}\\tlineage4\\t4\\tstub\\t2\\t2\\t0\\t0\\tcollection\\t${bundle.name}\\n' >> ${meta.id}.metadata.tsv
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
