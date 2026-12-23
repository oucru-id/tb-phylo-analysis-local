include { PARSE_FHIR      } from '../../modules/local/parse_fhir'
include { SNP_DISTANCE    } from '../../modules/local/snp_distance'
include { SNP_CLUSTERS    } from '../../modules/local/snp_clusters'
include { BUILD_ALIGNMENT } from '../../modules/local/build_alignment'
include { asFlag          } from './utils_params'

workflow SNP_MATRIX {
    take:
    bundles      // [ meta, bundle ]
    fasta

    main:
    ch_versions = channel.empty()

    PARSE_FHIR(bundles)
    ch_versions = ch_versions.mix(PARSE_FHIR.out.versions.first())

    // sorted so staging order, and therefore the task hash, does not depend on
    // the order the bundles happened to arrive in
    ch_variants = PARSE_FHIR.out.variants
        .map { _meta, variants -> variants }
        .toSortedList { left, right -> left.name <=> right.name }

    SNP_DISTANCE(ch_variants, fasta)
    SNP_CLUSTERS(SNP_DISTANCE.out.matrix, SNP_DISTANCE.out.metadata)
    ch_versions = ch_versions.mix(SNP_DISTANCE.out.versions, SNP_CLUSTERS.out.versions)

    ch_alignment = channel.empty()
    if (asFlag(params.publish_alignment)) {
        BUILD_ALIGNMENT(ch_variants, fasta)
        ch_alignment = BUILD_ALIGNMENT.out.alignment
        ch_versions = ch_versions.mix(BUILD_ALIGNMENT.out.versions)
    }

    emit:
    matrix    = SNP_DISTANCE.out.matrix
    npy       = SNP_DISTANCE.out.npy
    metadata  = SNP_DISTANCE.out.metadata
    positions = SNP_DISTANCE.out.positions
    clusters  = SNP_CLUSTERS.out.clusters
    pairs     = SNP_CLUSTERS.out.pairs
    stats     = SNP_CLUSTERS.out.stats
    alignment = ch_alignment
    versions  = ch_versions
}
