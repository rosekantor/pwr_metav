process BBDUK_ENTROPY {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.filtered.interleaved.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.id}.bbduk.log"),                      emit: log
    tuple val(meta), path("${meta.id}.*.stats.tsv"),                    emit: stats

    script:
    def xmx = Math.max(1, (task.memory.toGiga() * 0.8) as int)
    """
    bbduk.sh \\
        -Xmx${xmx}g \\
        in=${reads} int=t \\
        out=${meta.id}.filtered.interleaved.fastq.gz \\
        minlength=0 entropy=${params.entropy} \\
        threads=${task.cpus} \\
        ${task.ext.args ?: ''} \\
        2> ${meta.id}.bbduk.log

    read_stats.sh ${meta.id} 5 filtered ${task.cpus} ${meta.id}.filtered.interleaved.fastq.gz > ${meta.id}.filtered.stats.tsv
    """
}
