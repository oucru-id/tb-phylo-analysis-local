include { BUNDLES    } from '../subworkflows/local/bundles'
include { SNP_MATRIX } from '../subworkflows/local/snp_matrix'
include { UPLOAD     } from '../subworkflows/local/upload'
include { BUILD_TREE } from '../modules/local/build_tree'
include { asFlag     } from '../subworkflows/local/utils_params'

workflow PHYLO {
    main:
    def fasta = file(params.reference, checkIfExists: true)
    ch_versions = channel.empty()

    BUNDLES()
    ch_versions = ch_versions.mix(BUNDLES.out.versions)

    SNP_MATRIX(BUNDLES.out.bundles, fasta)
    ch_versions = ch_versions.mix(SNP_MATRIX.out.versions)

    BUILD_TREE(SNP_MATRIX.out.matrix, SNP_MATRIX.out.npy, SNP_MATRIX.out.metadata)
    ch_versions = ch_versions.mix(BUILD_TREE.out.versions)

    ch_upload = channel.empty()
    if (asFlag(params.upload_results)) {
        UPLOAD(SNP_MATRIX.out.matrix)
        ch_upload = UPLOAD.out.result
        ch_versions = ch_versions.mix(UPLOAD.out.versions)
    }

    def versions_header = ("\"Workflow\":\n    TB-phylo-local: ${workflow.manifest.version}\n" +
                           "    Nextflow: ${nextflow.version}\n" +
                           "    reference: ${fasta.name}\n" +
                           "    snp_threshold: ${params.snp_threshold}\n" +
                           "    min_variant_depth: ${params.min_variant_depth}\n" +
                           "    min_variant_af: ${params.min_variant_af}\n" +
                           "    outgroup: ${params.outgroup}\n").toString()
    ch_versions
        .unique()
        .collectFile(name: 'versions_collected.yml', sort: true, newLine: true)
        .map { collected -> versions_header + collected.text }
        .collectFile(name: 'software_versions.yml', storeDir: "${params.outdir}/pipeline_info")

    emit:
    matrix   = SNP_MATRIX.out.matrix
    tree     = BUILD_TREE.out.tree
    clusters = SNP_MATRIX.out.clusters
    upload   = ch_upload
}
