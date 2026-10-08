// Unaligned CRAM -> interleaved fastq.gz (same layout as the fastq inputs). Assumes reads are name-collated and that
// no reference is required.
process SAMTOOLS_CRAM2FASTQ {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(cram)

    output:
    tuple val(meta), path("${meta.id}.interleaved.fastq.gz"), emit: reads

    script:
    """
    samtools fastq \\
        -@ ${task.cpus} \\
        -N \\
        -o ${meta.id}.interleaved.fastq.gz \\
        -0 /dev/null \\
        -s /dev/null \\
        ${task.ext.args ?: ''} \\
        ${cram}
    """
}
