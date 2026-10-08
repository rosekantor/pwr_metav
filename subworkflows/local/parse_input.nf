// Turns either --samplesheet or the glob params (--input / --input_paired) into
// the two channels the workflow needs. meta.layout is 'interleaved', 'paired' or 'cram'.
//
// Samplesheet columns (header required, any order, extra columns ignored):
//   sample    unique ID: letters, digits, '.', '_' or '-' only
//   fastq_1   interleaved fastq.gz (if fastq_2 is empty) or R1 (if fastq_2 is given)
//   fastq_2   R2 fastq.gz (optional)
//   cram      unaligned, name-collated CRAM (use instead of fastq_1/fastq_2)
// Each row needs either fastq_1 (+ optional fastq_2) or cram, never both.
// Relative paths resolve against the directory Nextflow is launched from.

def splitGlobs(String globs) {
    // split on commas that are not inside {} so 'x_{R1,R2}.fastq.gz' stays whole
    return globs.split(/,(?![^{]*\})/).collect { g -> g.trim() }
}

// Returns a list of problem descriptions for one row (empty if the row is fine).
def checkSamplesheetRow(row, int line) {
    def problems = []
    def id   = (row.sample ?: '').trim()
    def fq1  = (row.fastq_1 ?: '').trim()
    def fq2  = (row.fastq_2 ?: '').trim()
    def cram = (row.cram ?: '').trim()

    if (!id) {
        problems << 'sample is empty'
    } else if (!(id ==~ /[A-Za-z0-9._-]+/)) {
        problems << "sample ID '${id}' may only contain letters, digits, '.', '_' and '-'"
    }
    if (cram && (fq1 || fq2)) { problems << "give either 'cram' or 'fastq_1'/'fastq_2', not both" }
    if (!cram && !fq1)        { problems << "needs 'fastq_1' or 'cram'" }
    if (fq2 && !fq1)          { problems << "'fastq_2' given without 'fastq_1'" }
    if (fq1 && fq1 == fq2)    { problems << "'fastq_1' and 'fastq_2' are the same file" }

    if (cram) {
        if (!cram.endsWith('.cram'))  { problems << "'${cram}' must end in .cram" }
        else if (!file(cram).exists()) { problems << "file not found: ${cram}" }
    }
    [fq1, fq2].findAll { f -> f }.each { f ->
        if (!(f ==~ /.*\.(fastq|fq)\.gz/)) { problems << "'${f}' must end in .fastq.gz or .fq.gz" }
        else if (!file(f).exists())         { problems << "file not found: ${f}" }
    }
    return problems.collect { msg -> "  row ${line} (${id ?: '?'}): ${msg}" }
}

// Builds [meta, reads] for a row that has already passed checkSamplesheetRow.
def parseSamplesheetRow(row) {
    def id   = row.sample.trim()
    def fq1  = (row.fastq_1 ?: '').trim()
    def fq2  = (row.fastq_2 ?: '').trim()
    def cram = (row.cram ?: '').trim()
    if (cram) { return [[id: id, layout: 'cram'], file(cram)] }
    if (fq2)  { return [[id: id, layout: 'paired'], [file(fq1), file(fq2)]] }
    return [[id: id, layout: 'interleaved'], file(fq1)]
}

workflow PARSE_INPUT {
    main:
    def haveSheet = params.samplesheet as boolean
    def haveGlobs = (params.input || params.input_paired) as boolean
    if (haveSheet && haveGlobs) { error "Use either --samplesheet or --input/--input_paired, not both" }
    if (!haveSheet && !haveGlobs) { error "Please provide --samplesheet (or --input and/or --input_paired)" }

    def ch_all = channel.empty()

    if (haveSheet) {
        ch_all = channel.fromPath(params.samplesheet, checkIfExists: true)
            .splitCsv(header: true)
            .toList()
            .flatMap { rows ->
                if (!rows) { error "Samplesheet '${params.samplesheet}' has no rows" }
                if (!rows[0].containsKey('sample') || !(rows[0].containsKey('fastq_1') || rows[0].containsKey('cram'))) {
                    error "Samplesheet header must include 'sample' and 'fastq_1' and/or 'cram' (found: ${rows[0].keySet().join(', ')})"
                }
                def ids = rows.collect { r -> (r.sample ?: '').trim() }
                def dups = ids.findAll { id -> id && ids.count(id) > 1 }.unique()
                def problems = []
                if (dups) { problems << "  duplicate sample IDs: ${dups.join(', ')}" }
                rows.eachWithIndex { row, i -> problems.addAll(checkSamplesheetRow(row, i + 2)) }
                if (problems) { error "Samplesheet '${params.samplesheet}' has problems:\n${problems.join('\n')}" }
                rows.collect { row -> parseSamplesheetRow(row) }
            }
    }
    else {
        if (params.input) {
            splitGlobs(params.input as String).each { pattern ->
                if (pattern.endsWith('.cram')) {
                    ch_all = ch_all.mix(
                        channel.fromPath(pattern, checkIfExists: true)
                            .map { f -> [[id: f.simpleName, layout: 'cram'], f] }
                    )
                } else {
                    ch_all = ch_all.mix(
                        channel.fromPath(pattern, checkIfExists: true)
                            .map { f -> [[id: f.name.replaceFirst(/\.(fastq|fq)\.gz$/, ''), layout: 'interleaved'], f] }
                    )
                }
            }
        }
        if (params.input_paired) {
            splitGlobs(params.input_paired as String).each { pattern ->
                ch_all = ch_all.mix(
                    channel.fromFilePairs(pattern, size: 2, checkIfExists: true)
                        .map { id, files -> [[id: id, layout: 'paired'], files] }
                )
            }
        }
    }

    // glob inputs can collide too: fail early on duplicate IDs
    ch_checked = ch_all
        .toList()
        .flatMap { items ->
            def ids = items.collect { meta, _f -> meta.id }
            def dups = ids.findAll { id -> ids.count(id) > 1 }.unique()
            if (dups) { error "Duplicate sample IDs: ${dups.join(', ')}" }
            items
        }

    emit:
    fastq = ch_checked.filter { meta, _f -> meta.layout != 'cram' }
    cram  = ch_checked.filter { meta, _f -> meta.layout == 'cram' }
}
