include { samplesheetToList                        } from 'plugin/nf-schema'
include { FETCH_FHIR; FETCH_FHIR_WITH_TOKEN_FILE   } from '../../modules/local/fetch_fhir'
include { asFlag                                   } from './utils_params'

// A bundle is named <id>.genomic.fhir.json (current) or <id>.merged.fhir.json
// (the earlier generation); both carry the components the parser reads.
def sampleIdOf(String filename) {
    def suffixes = ['.genomic.fhir.json', '.merged.fhir.json', '.fhir.json', '.json']
    def suffix = suffixes.find { candidate -> filename.endsWith(candidate) }
    return suffix ? filename.substring(0, filename.length() - suffix.length()) : filename
}

def samplesFromDirectory(String directory, String role) {
    def samples = []
    files("${directory}/*.json").sort { f -> f.name }.each { f ->
        if (f.name == 'README.md' || f.name.startsWith('.')) {
            return
        }
        samples << [meta: [id: sampleIdOf(f.name), role: role], bundle: f]
    }
    return samples
}

def samplesFromSheet(String sheet) {
    def samples = []
    def rows = samplesheetToList(sheet, "${projectDir}/assets/schema_input.json")
    rows.eachWithIndex { row, index ->
        def meta = row[0]
        def bundle = row[1]
        if (bundle == null || bundle.toString() == '') {
            error "samplesheet line ${index + 2} (${meta.id}): the bundle column is empty"
        }
        samples << [meta: [id: meta.id, role: meta.role ?: 'query'], bundle: bundle]
    }
    return samples
}

def validateSamples(samples) {
    if (!samples) {
        error "No FHIR bundles found. Give --input samplesheet.csv, --fhir_dir with " +
              "<id>.genomic.fhir.json files, or --use_fhir_server true with --fhir_server_url."
    }
    def seen = [:]
    samples.each { sample ->
        def id = sample.meta.id
        if (!(id ==~ /^[A-Za-z0-9][A-Za-z0-9._-]{0,39}$/)) {
            error "Sample id '${id}' (${sample.bundle}): use 1-40 letters, digits, '.', '_' " +
                  "or '-', starting with a letter or digit"
        }
        if (seen.containsKey(id)) {
            error "Sample id '${id}' appears twice: ${seen[id]} and ${sample.bundle}. " +
                  "The same bundle in both --fhir_dir and --anchor_dir is the usual cause."
        }
        seen[id] = sample.bundle
    }
    def queries = samples.count { s -> s.meta.role == 'query' }
    def anchors = samples.size() - queries
    if (queries == 0) {
        error "Every bundle was loaded as an anchor; there is nothing to analyse. " +
              "Put the cohort in --fhir_dir (currently ${params.fhir_dir})."
    }
    if (samples.size() < 2) {
        log.warn "Only ${samples.size()} sample: distances and the tree will be trivial"
    }
    log.info "Bundles: ${samples.size()} (query: ${queries}, anchor: ${anchors})"
}

workflow BUNDLES {
    main:
    ch_versions = channel.empty()
    def anchors = params.anchor_dir ? samplesFromDirectory(params.anchor_dir.toString(), 'anchor') : []

    if (asFlag(params.use_fhir_server)) {
        if (!params.fhir_server_url) {
            error "--use_fhir_server true needs --fhir_server_url"
        }
        log.info "Fetching bundles from ${params.fhir_server_url}"
        if (params.fhir_auth == 'token_file') {
            FETCH_FHIR_WITH_TOKEN_FILE(file(params.access_token_file, checkIfExists: true))
            ch_fetched = FETCH_FHIR_WITH_TOKEN_FILE.out.bundles
            ch_versions = ch_versions.mix(FETCH_FHIR_WITH_TOKEN_FILE.out.versions)
        } else {
            FETCH_FHIR()
            ch_fetched = FETCH_FHIR.out.bundles
            ch_versions = ch_versions.mix(FETCH_FHIR.out.versions)
        }
        if (anchors) {
            log.info "Anchors: ${anchors.size()} from ${params.anchor_dir}"
        }
        ch_bundles = ch_fetched
            .flatten()
            .map { bundle -> [[id: sampleIdOf(bundle.name), role: 'query'], bundle] }
            .mix(channel.fromList(anchors).map { sample -> [sample.meta, sample.bundle] })
    } else {
        def samples = (params.input ? samplesFromSheet(params.input.toString())
                                    : samplesFromDirectory(params.fhir_dir.toString(), 'query')) + anchors
        validateSamples(samples)
        ch_bundles = channel.fromList(samples).map { sample -> [sample.meta, sample.bundle] }
    }

    emit:
    bundles  = ch_bundles
    versions = ch_versions
}
