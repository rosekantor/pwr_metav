process CLUMPIFY_DEDUP {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.deduped.interleaved.fastq*"), emit: reads
    tuple val(meta), path("${meta.id}.clumpify.log"),                 emit: log
    tuple val(meta), path("${meta.id}.*.stats.tsv"),                  emit: stats

    script:
    // heap: 80% of the memory request, or of params.clumpify_memory when none is requested
    // (slurm_nomem, cluster). Clumpify's footprint grows with the number of reads.
    def mem_gb = (task.memory ?: (params.clumpify_memory as MemoryUnit)).toGiga()
    def xmx    = Math.max(1, (mem_gb * 0.8) as int)
    def out = "${meta.id}.deduped.interleaved.fastq" + (params.compress_intermediates.toString().toBoolean() ? '.gz' : '')
    // Temp space (--clumpify_tmpdir, e.g. node-local SSD): a private directory per task,
    // removed on exit. Unset = clumpify's default (the task directory).
    def tmp_setup = params.clumpify_tmpdir ?
        "mkdir -p ${params.clumpify_tmpdir}\nclumpify_tmp=\$(mktemp -d ${params.clumpify_tmpdir}/clumpify_${meta.id}.XXXXXX)\ntrap 'rm -rf \"\$clumpify_tmp\"' EXIT" : ''
    def tmp_arg = params.clumpify_tmpdir ? 'tmpdir=$clumpify_tmp usetmpdir=t' : ''
    """
    ${tmp_setup}

    clumpify.sh \\
        -Xmx${xmx}g \\
        in=${reads} int=t \\
        out=${out} \\
        dedupe=t subs=0 allowns=f groups=auto \\
        threads=${task.cpus} \\
        -eoom \\
        ${tmp_arg} \\
        ${task.ext.args ?: ''} \\
        2> ${meta.id}.clumpify.log

    # counts come from clumpify's own log; fall back to counting the reads if that fails
    tool_stats.py ${meta.id} 4 deduped clumpify_log ${meta.id}.clumpify.log > ${meta.id}.deduped.stats.tsv \
        || read_stats.sh ${meta.id} 4 deduped ${task.cpus} ${out} > ${meta.id}.deduped.stats.tsv
    """
}
