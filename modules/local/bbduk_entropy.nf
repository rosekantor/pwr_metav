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
    // heap: 80% of the memory request, or params.jvm_mem_gb when none is requested (bbduk streams, so this stays small)
    def xmx = Math.max(1, (task.memory ? task.memory.toGiga() * 0.8 : params.jvm_mem_gb) as int)
    """
    bbduk.sh \\
        -Xmx${xmx}g \\
        in=${reads} int=t \\
        out=${meta.id}.filtered.interleaved.fastq.gz \\
        minlength=0 entropy=${params.entropy} \\
        threads=${task.cpus} \\
        ${task.ext.args ?: ''} \\
        2> ${meta.id}.bbduk.log

    # counts come from bbduk's own log; fall back to counting the reads if that fails
    tool_stats.py ${meta.id} 5 filtered bbduk_log ${meta.id}.bbduk.log > ${meta.id}.filtered.stats.tsv \
        || read_stats.sh ${meta.id} 5 filtered ${task.cpus} ${meta.id}.filtered.interleaved.fastq.gz > ${meta.id}.filtered.stats.tsv
    """
}
