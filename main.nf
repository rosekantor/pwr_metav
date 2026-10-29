#!/usr/bin/env nextflow

// Entry point. See README.md for usage. Reading order:
//   subworkflows/local/parse_input.nf   samplesheet / glob parsing and validation
//   workflows/read_preprocess.nf        the pipeline, in step order
//   modules/local/*.nf                  one process per tool

include { PARSE_INPUT     } from './subworkflows/local/parse_input'
include { READ_PREPROCESS } from './workflows/read_preprocess'

workflow {
    if (!params.deacon_index) { error "Please provide --deacon_index (path to a deacon minimizer index)" }
    if (!(params.deacon_mode in ['deplete', 'enrich'])) {
        error "Please set --deacon_mode to 'deplete' or 'enrich' (no default)"
    }
    if (!params.skip_esviritu.toString().toBoolean() && !params.esviritu_db) {
        error "Please provide --esviritu_db, or use --skip_esviritu"
    }
    if (!params.skip_gottcha2.toString().toBoolean() && !params.gottcha_db) {
        error "Please provide --gottcha_db, or use --skip_gottcha2"
    }

    if (!(params.publish_reads_mode in ['copy', 'link'])) {
        error "--publish_reads_mode must be 'copy' or 'link' (got '${params.publish_reads_mode}')"
    }
    if (params.publish_reads_mode == 'link') {
        // a hard link cannot cross filesystems: check now rather than after the first sample finishes
        def out = file(params.outdir)
        out.mkdirs()
        if (java.nio.file.Files.getFileStore(out) != java.nio.file.Files.getFileStore(workflow.workDir)) {
            error "--publish_reads_mode link needs --outdir (${out}) and the work directory (${workflow.workDir}) on the same filesystem; use 'copy' or move one of them"
        }
    }

    PARSE_INPUT()
    READ_PREPROCESS(PARSE_INPUT.out.fastq, PARSE_INPUT.out.cram)
}
