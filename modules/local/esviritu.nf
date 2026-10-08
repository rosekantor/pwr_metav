// fastp and host filtering are skipped (-q False -f False): done upstream.
process ESVIRITU {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(reads)
    path db

    output:
    tuple val(meta), path("${meta.id}_esviritu"), emit: results

    script:
    """
    EsViritu \\
        -r ${reads} \\
        -s ${meta.id} \\
        -o ${meta.id}_esviritu \\
        -p interleaved \\
        -t ${task.cpus} \\
        -q False \\
        -f False \\
        --keep False \\
        --db ${db} \\
        ${task.ext.args ?: ''}
    """
}
