// Unaligned CRAM -> interleaved fastq (same layout as the fastq inputs). Assumes reads are
// name-collated and that no reference is required. Compressed only if
// params.compress_intermediates is set.
process SAMTOOLS_CRAM2FASTQ {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(cram)

    output:
    tuple val(meta), path("${meta.id}.interleaved.fastq*"), emit: reads

    script:
    def out = "${meta.id}.interleaved.fastq" + (params.compress_intermediates.toString().toBoolean() ? '.gz' : '')
    """
    samtools fastq \\
        -@ ${task.cpus} \\
        -N \\
        -o ${out} \\
        -0 /dev/null \\
        -s /dev/null \\
        ${task.ext.args ?: ''} \\
        ${cram}
    """
}
