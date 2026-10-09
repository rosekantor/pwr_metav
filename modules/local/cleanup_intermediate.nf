// Deletes one intermediate file from the work directory. Runs inside the Nextflow head job
// (an `exec` process), so it never occupies a SLURM node. The workflow only feeds it a file
// after every process that reads that file has finished.
//
// Safety: refuses to delete anything that is not inside the work directory, so a user's
// input files can never be removed.
process CLEANUP_INTERMEDIATE {
    tag "${meta.id}"

    input:
    // val, not path: exec processes don't stage inputs, so a path() here would be a bare
    // relative name. A val keeps the absolute path of the upstream output.
    tuple val(meta), val(victim)

    exec:
    def real = victim.toRealPath()
    def work = workflow.workDir.toRealPath()
    if (!real.startsWith(work)) {
        error "Refusing to delete ${real}: it is outside the work directory ${work}"
    }
    real.delete()
}
