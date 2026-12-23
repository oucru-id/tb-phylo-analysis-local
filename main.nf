#!/usr/bin/env nextflow

include { paramsSummaryLog    } from 'plugin/nf-schema'
include { validateTypedParams } from './subworkflows/local/utils_params'
include { PHYLO               } from './workflows/phylo'

workflow {
    main:
    log.info """\
        TB phylogeny (local) ${workflow.manifest.version}: SNP distances and a Newick tree from HL7 FHIR Genomics bundles
        ${workflow.manifest.homePage}
        """.stripIndent()
    if (params.results_dir) {
        error "--results_dir was renamed to --outdir in 2.0.0"
    }
    if (workflow.resume && nextflow.version.toString() in ['26.04.0', '26.04.1']) {
        log.warn "Nextflow ${nextflow.version} does not re-run a task when a parameter it uses " +
                 "has changed, so -resume can reuse results made with other settings. " +
                 "Update Nextflow, or run without -resume after changing parameters."
    }
    if (params.use_fhir_server && !params.fhir_server_url) {
        error "--use_fhir_server true needs --fhir_server_url"
    }
    validateTypedParams()
    log.info paramsSummaryLog(workflow)
    PHYLO()
}
