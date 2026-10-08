// Used twice; ext.stage (set in conf/modules.config) distinguishes outputs.
process SOURMASH_SKETCH {
    tag "${meta.id}"
    label 'process_low'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.sig.gz"), emit: sig

    script:
    def sig = "${meta.id}.${task.ext.stage}.sourmash.query_metagenome.k${params.sourmash_ksize}.scaled${params.sourmash_scaled}.abund.sig.gz"
    """
    sourmash scripts singlesketch \\
        ${reads} \\
        --name "${meta.id}" \\
        -p dna,k=${params.sourmash_ksize},scaled=${params.sourmash_scaled},abund \\
        -o "${sig}"
    """
}
