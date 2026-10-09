// Adapter/quality trimming only: no merging. Takes an interleaved fastq.gz or a pair of
// fastq.gz files (meta.layout) and always writes interleaved fastq. fastp only writes
// interleaved output via --stdout (single-threaded), so the stream is either gzipped here
// (params.compress_intermediates) or written as plain fastq, which is faster.
process FASTP {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.trimmed.interleaved.fastq*"), emit: reads
    tuple val(meta), path("${meta.id}.fastp.json"),                  emit: json
    tuple val(meta), path("${meta.id}.fastp.html"),                  emit: html
    tuple val(meta), path("${meta.id}.*.stats.tsv"),                 emit: stats

    script:
    def in_args = meta.layout == 'paired' ? "--in1 ${reads[0]} --in2 ${reads[1]}" : "--interleaved_in --in1 ${reads}"
    // .toString().toBoolean(): a value given on the command line arrives as a String, and 'false' is truthy
    def gz      = params.compress_intermediates.toString().toBoolean()
    def out     = "${meta.id}.trimmed.interleaved.fastq" + (gz ? '.gz' : '')
    def sink    = gz ? "| gzip -4 -c > ${out}" : "> ${out}"
    """
    set -o pipefail

    fastp \\
        ${in_args} \\
        --stdout \\
        --json ${meta.id}.fastp.json \\
        --html ${meta.id}.fastp.html \\
        -w ${Math.min(task.cpus, 16)} \\
        -l 50 \\
        --dont_eval_duplication \\
        --trim_poly_g --poly_g_min_len=5 \\
        -x --poly_x_min_len=10 \\
        -y --complexity_threshold=30 \\
        ${task.ext.args ?: ''} \\
      ${sink}

    read_stats.sh ${meta.id} 1 raw ${task.cpus} ${reads} > ${meta.id}.raw.stats.tsv
    read_stats.sh ${meta.id} 2 trimmed ${task.cpus} ${out} > ${meta.id}.trimmed.stats.tsv
    """
}
