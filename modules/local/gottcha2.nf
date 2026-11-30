process GOTTCHA2 {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(reads)
    path db

    output:
    tuple val(meta), path("${meta.id}_gottcha2"), emit: results

    script:
    """
    gottcha2 fast-profile \
        -i ${reads} \
        -d ${db} \
        -o ${meta.id}_gottcha2 \
        -t ${task.cpus}
    """
}
