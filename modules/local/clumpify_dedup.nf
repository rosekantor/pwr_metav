process CLUMPIFY_DEDUP {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.deduped.interleaved.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.id}.clumpify.log"),                 emit: log
    tuple val(meta), path("${meta.id}.*.stats.tsv"),                  emit: stats

    script:
    def xmx = Math.max(1, (task.memory.toGiga() * 0.8) as int)
    def tmp = params.clumpify_tmpdir ? "tmpdir=${params.clumpify_tmpdir} usetmpdir=t" : ''
    """
    clumpify.sh \\
        -Xmx${xmx}g \\
        in=${reads} int=t \\
        out=${meta.id}.deduped.interleaved.fastq.gz \\
        dedupe=t subs=0 allowns=f groups=auto \\
        threads=${task.cpus} \\
        -eoom \\
        ${tmp} \\
        ${task.ext.args ?: ''} \\
        2> ${meta.id}.clumpify.log

    read_stats.sh ${meta.id} 4 deduped ${task.cpus} ${meta.id}.deduped.interleaved.fastq.gz > ${meta.id}.deduped.stats.tsv
    """
}
