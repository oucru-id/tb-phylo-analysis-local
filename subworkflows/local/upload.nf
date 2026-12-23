include { UPLOAD_MATRIX; UPLOAD_MATRIX_WITH_TOKEN_FILE } from '../../modules/local/upload_matrix'

workflow UPLOAD {
    take:
    matrix

    main:
    ch_versions = channel.empty()
    if (!params.fhir_server_url) {
        error "--upload_results true needs --fhir_server_url"
    }
    if (params.fhir_auth == 'token_file') {
        UPLOAD_MATRIX_WITH_TOKEN_FILE(matrix, file(params.access_token_file, checkIfExists: true))
        ch_result = UPLOAD_MATRIX_WITH_TOKEN_FILE.out.result
        ch_versions = ch_versions.mix(UPLOAD_MATRIX_WITH_TOKEN_FILE.out.versions)
    } else {
        UPLOAD_MATRIX(matrix)
        ch_result = UPLOAD_MATRIX.out.result
        ch_versions = ch_versions.mix(UPLOAD_MATRIX.out.versions)
    }

    emit:
    result   = ch_result
    versions = ch_versions
}
