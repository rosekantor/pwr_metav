include { SAMTOOLS_CRAM2FASTQ                } from '../modules/local/samtools_cram2fastq'
include { FASTP                              } from '../modules/local/fastp'
include { SOURMASH_SKETCH as SKETCH_TRIMMED  } from '../modules/local/sourmash_sketch'
include { SOURMASH_SKETCH as SKETCH_FINAL    } from '../modules/local/sourmash_sketch'
include { DEACON_FILTER                      } from '../modules/local/deacon_filter'
include { CLUMPIFY_DEDUP                     } from '../modules/local/clumpify_dedup'
include { BBDUK_ENTROPY                      } from '../modules/local/bbduk_entropy'
include { ESVIRITU                           } from '../modules/local/esviritu'
include { GOTTCHA2                           } from '../modules/local/gottcha2'

workflow READ_PREPROCESS {
    take:
    ch_fastq  // [ meta, interleaved_fastq_gz ] or [ meta, [R1, R2] ]
    ch_cram   // [ meta, cram ]

    main:
    SAMTOOLS_CRAM2FASTQ(ch_cram)

    ch_raw = ch_fastq.mix(SAMTOOLS_CRAM2FASTQ.out.reads)

    FASTP(ch_raw)

    // 3a. sketch of undepleted (trimmed) reads
    if (!params.skip_sourmash.toString().toBoolean()) {
        SKETCH_TRIMMED(FASTP.out.reads)
    }

    // 3b. host/rRNA depletion (or enrichment)
    def ch_index = channel.value(file(params.deacon_index, checkIfExists: true))
    DEACON_FILTER(FASTP.out.reads, ch_index)

    // 4-5. dedup then entropy filter
    CLUMPIFY_DEDUP(DEACON_FILTER.out.reads)
    BBDUK_ENTROPY(CLUMPIFY_DEDUP.out.reads)

    // 6a/6b. downstream of the final reads
    if (!params.skip_sourmash.toString().toBoolean()) {
        SKETCH_FINAL(BBDUK_ENTROPY.out.reads)
    }

    // read counts after each step -> one summary table
    FASTP.out.stats
        .mix(DEACON_FILTER.out.stats, CLUMPIFY_DEDUP.out.stats, BBDUK_ENTROPY.out.stats)
        .flatMap { _meta, files -> files }
        .collectFile(
            name: 'read_counts.tsv',
            seed: 'sample\tstep\tstage\treads\tbases\tmean_len\tstats_seconds\n',
            sort: { f -> f.text },
            storeDir: "${params.outdir}/summary"
        )

    if (!params.skip_esviritu.toString().toBoolean()) {
        def ch_db = channel.value(file(params.esviritu_db, checkIfExists: true))
        ESVIRITU(BBDUK_ENTROPY.out.reads, ch_db)
    }

    if (!params.skip_gottcha2.toString().toBoolean()) {
        def ch_db = channel.value(file(params.gottcha_db, checkIfExists: true))
        GOTTCHA2(BBDUK_ENTROPY.out.reads, ch_db)
    }
}
