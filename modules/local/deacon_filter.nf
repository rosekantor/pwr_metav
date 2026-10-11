// params.deacon_mode: 'deplete' (drop index hits) or 'enrich' (keep index hits)
process DEACON_FILTER {
    tag "${meta.id}"
    label 'process_high'

    input:
    tuple val(meta), path(reads)
    path index

    output:
    tuple val(meta), path("${meta.id}.${params.deacon_mode}d.interleaved.fastq*"), emit: reads
    tuple val(meta), path("${meta.id}.deacon.json"),                                  emit: summary
    tuple val(meta), path("${meta.id}.*.stats.tsv"),                                  emit: stats

    script:
    // deacon picks compression from the extension: plain .fastq is uncompressed
    def out = "${meta.id}.${params.deacon_mode}d.interleaved.fastq" + (params.compress_intermediates.toString().toBoolean() ? '.gz' : '')
    def deplete = params.deacon_mode == 'deplete' ? '--deplete' : ''
    """
    deacon filter \\
        ${deplete} \\
        --interleaved \\
        --threads ${task.cpus} \\
        --abs-threshold ${params.host_abs_threshold} \\
        --rel-threshold ${params.host_rel_threshold} \\
        --summary ${meta.id}.deacon.json \\
        --output ${out} \\
        ${task.ext.args ?: ''} \\
        ${index} \\
        ${reads}

    # counts come from deacon's own summary; fall back to counting the reads if that fails
    tool_stats.py ${meta.id} 3 ${params.deacon_mode}d deacon_json ${meta.id}.deacon.json > ${meta.id}.${params.deacon_mode}d.stats.tsv \
        || read_stats.sh ${meta.id} 3 ${params.deacon_mode}d ${task.cpus} ${out} > ${meta.id}.${params.deacon_mode}d.stats.tsv
    """
}
