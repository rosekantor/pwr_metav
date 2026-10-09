include { SAMTOOLS_CRAM2FASTQ                } from '../modules/local/samtools_cram2fastq'
include { FASTP                              } from '../modules/local/fastp'
include { SOURMASH_SKETCH as SKETCH_TRIMMED  } from '../modules/local/sourmash_sketch'
include { SOURMASH_SKETCH as SKETCH_FINAL    } from '../modules/local/sourmash_sketch'
include { DEACON_FILTER                      } from '../modules/local/deacon_filter'
include { CLUMPIFY_DEDUP                     } from '../modules/local/clumpify_dedup'
include { BBDUK_ENTROPY                      } from '../modules/local/bbduk_entropy'
include { ESVIRITU                           } from '../modules/local/esviritu'
include { CLEANUP_INTERMEDIATE               } from '../modules/local/cleanup_intermediate'

workflow READ_PREPROCESS {
    take:
    ch_fastq  // [ meta, interleaved_fastq_gz ] or [ meta, [R1, R2] ]
    ch_cram   // [ meta, cram ]

    main:
    SAMTOOLS_CRAM2FASTQ(ch_cram)

    ch_raw = ch_fastq.mix(SAMTOOLS_CRAM2FASTQ.out.reads)

    FASTP(ch_raw)

    // 3a. sketch of undepleted (trimmed) reads
    SKETCH_TRIMMED(FASTP.out.reads)

    // 3b. host/rRNA depletion (or enrichment)
    def ch_index = channel.value(file(params.deacon_index, checkIfExists: true))
    DEACON_FILTER(FASTP.out.reads, ch_index)

    // 4-5. dedup then entropy filter
    CLUMPIFY_DEDUP(DEACON_FILTER.out.reads)
    BBDUK_ENTROPY(CLUMPIFY_DEDUP.out.reads)

    // 6a/6b. downstream of the final reads
    SKETCH_FINAL(BBDUK_ENTROPY.out.reads)

    // Optional eager cleanup (--cleanup_intermediates): each intermediate is deleted once every
    // process that reads it has finished. Joining on the consumers' outputs is the signal.
    // The final reads are never deleted. Note: this prevents -resume from reusing the
    // deleted steps (see README).
    // (.toString().toBoolean(): a value given on the command line arrives as a String, and 'false' is truthy)
    if (params.cleanup_intermediates.toString().toBoolean()) {
        // CRAM-derived fastq: read only by FASTP
        def ch_cram_fastq = SAMTOOLS_CRAM2FASTQ.out.reads
            .join(FASTP.out.reads)
            .map { meta, victim, _done -> [meta, victim] }
        // trimmed reads: read by the sketch and by deacon
        def ch_trimmed = FASTP.out.reads
            .join(SKETCH_TRIMMED.out.sig)
            .join(DEACON_FILTER.out.reads)
            .map { meta, victim, _sig, _done -> [meta, victim] }
        // deacon output: read only by clumpify
        def ch_depleted = DEACON_FILTER.out.reads
            .join(CLUMPIFY_DEDUP.out.reads)
            .map { meta, victim, _done -> [meta, victim] }
        // clumpify output: read only by bbduk
        def ch_deduped = CLUMPIFY_DEDUP.out.reads
            .join(BBDUK_ENTROPY.out.reads)
            .map { meta, victim, _done -> [meta, victim] }

        CLEANUP_INTERMEDIATE(ch_cram_fastq.mix(ch_trimmed, ch_depleted, ch_deduped))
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
}
