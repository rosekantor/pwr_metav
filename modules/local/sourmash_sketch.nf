// Used twice; ext.stage (set in conf/modules.config) distinguishes outputs.
//
// sourmash `singlesketch` is single-threaded and, on a very large sample, takes hours. Here the
// reads are decompressed once, split into whole-FASTQ-record blocks across N workers
// (bin/fastq_fanout.py), each worker sketches its share, and the partial sketches are merged
// with `sourmash sig merge`. Merging abundance sketches sums the abundances, so the result is
// the same as sketching all the reads in one go. Workers = params.sourmash_workers, or the
// task's CPUs if unset; 1 worker sketches the file directly.
process SOURMASH_SKETCH {
    tag "${meta.id}"
    label 'process_low'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.sig.gz"), emit: sig

    script:
    def sig     = "${meta.id}.${task.ext.stage}.sourmash.query_metagenome.k${params.sourmash_ksize}.scaled${params.sourmash_scaled}.abund.sig.gz"
    def workers = params.sourmash_workers ? (params.sourmash_workers as int) : task.cpus
    def sketch  = "sourmash scripts singlesketch"
    def pstring = "dna,k=${params.sourmash_ksize},scaled=${params.sourmash_scaled},abund"
    def reader  = reads.name.endsWith('.gz') ? "pigz -dc ${reads}" : "cat ${reads}"
    if (workers <= 1) {
        """
        ${sketch} ${reads} --name "${meta.id}" -p ${pstring} -o "${sig}"
        """
    } else {
        """
        set -o pipefail

        ${reader} \\
          | fastq_fanout.py --workers ${workers} -- \\
                ${sketch} - --name "${meta.id}" -p ${pstring} -o part_{}.sig.gz

        sourmash sig merge part_*.sig.gz --name "${meta.id}" -o "${sig}"
        rm -f part_*.sig.gz
        """
    }
}
