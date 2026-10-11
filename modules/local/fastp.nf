// Adapter/quality trimming. Takes an interleaved fastq.gz or a pair of
// fastq.gz files (meta.layout) and always writes interleaved fastq. fastp only writes
// interleaved output via --stdout (a single stream), so the stream is either compressed here
// with pigz (parallel gzip; params.compress_intermediates) or written as plain fastq.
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
    // added .toString().toBoolean() because a value given on the command line arrives as a String, and 'false' is truthy
    def gz      = params.compress_intermediates.toString().toBoolean()
    def out     = "${meta.id}.trimmed.interleaved.fastq" + (gz ? '.gz' : '')
    def sink    = gz ? "| pigz -p ${task.cpus} -4 -c > ${out}" : "> ${out}"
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

    # raw and trimmed counts come from fastp's own JSON (no extra pass over the reads)
    fastp_stats.py ${meta.id} ${meta.id}.fastp.json ${meta.id}.raw.stats.tsv ${meta.id}.trimmed.stats.tsv
    """
}
