# PWR_metav

**P**rocessing **W**astewater **R**eads for **M**etaviromics. A Nextflow (DSL2) pipeline that preprocesses paired-end Illumina reads from untargeted
wastewater metagenomics: adapter/quality trimming, host and rRNA depletion, deduplication,
low-complexity filtering, sourmash sketching, and EsViritu virus detection.

Software is managed with [pixi](https://pixi.sh) (including Nextflow itself). Reference data
(deacon index, EsViritu database) is **not** shipped with the repo; you must pass paths to it.

## Workflow

```mermaid
%%metro title: PWR_metav
%%metro line: main | Main
%%metro line: esv | ESV
%%metro line: g2 | G2
%%metro file: FASTQ_IN | FASTQ
%%metro file: CRAM_IN | CRAM
%%metro file: ESV_OUT | TSV
%%metro file: G2_OUT | TSV
%%metro file: FASTQ_OUT | FASTQ


graph LR
    subgraph read_preprocess [Read Preprocess]
        cram2fastq([Samtools cram2fastq])
        fastp([Fastp])
        deacon_filter([Deacon Filter])
        clumpify_dedup([Clumpify Dedup])
        bbduk_entropy([Bbduk Entropy])
        CRAM_IN -->|main,g2,esv| cram2fastq
        FASTQ_IN -->|main,g2,esv| fastp
        cram2fastq -->|main,g2,esv| fastp
        fastp -->|main,g2,esv| deacon_filter
        deacon_filter -->|main,g2,esv| clumpify_dedup
        clumpify_dedup -->|main,g2,esv| bbduk_entropy
                bbduk_entropy -->|main| FASTQ_OUT

    end

    subgraph analysis [Analysis]
        esviritu([EsViritu])
        gottcha2([Gottcha2])
        bbduk_entropy -->|esv| esviritu
        bbduk_entropy -->|g2| gottcha2
        esviritu -->|esv| ESV_OUT
        gottcha2 -->|g2| G2_OUT
    end
end
```

After fastp, reads are **interleaved** (R1/R2 alternating in one `fastq.gz`) for the rest of
the pipeline, whatever the input layout. Paired input files are interleaved by fastp.

| Step | Tool | Notes |
|---|---|---|
| CRAM to fastq (optional) | samtools | Unaligned CRAM, one sample per file, assumed name-collated; no reference needed |
| Trim | fastp | `-l 50`, poly-G (min 5) and poly-X (min 10) trimming, low-complexity filter (`-y`, threshold 30), duplicate evaluation off |
| Sketch (undepleted) | sourmash `scripts singlesketch` | One combined signature. Reads are split across parallel workers and the partial sketches merged (see below) |
| Deplete or enrich | deacon `filter --interleaved` | Index supplied by the user; mode has no default, abundance thresholds configurable |
| Dedup | clumpify (bbmap) | `dedupe=t subs=0 allowns=f` |
| Entropy filter | bbduk (bbmap) | `entropy=0.6` (configurable) |
| Sketch (final) | sourmash | Same settings as the first sketch |
| Virus detection | EsViritu | fastp and host filtering are skipped (`-q False -f False`); already done upstream |

## Quick start

```bash
git clone https://github.com/rosekantor/pwr_metav pwr_metav && cd pwr_metav
pixi install                     # creates the environment (Nextflow + all tools)

pixi run nextflow run . -profile local \
  --samplesheet my_samplesheet.csv \
  --deacon_index /path/to/index.idx \
  --deacon_mode deplete \
  --esviritu_db /path/to/esviritu_DB/v3.2.4 \
  --outdir results
```

The pixi environment resolves for `osx-arm64` and `linux-64`, so the same command works on a
Mac and on an HPC login or compute node.

## Inputs

Provide **either** a samplesheet **or** glob patterns, not both.

### Samplesheet (`--samplesheet`)

CSV with a header. See [assets/samplesheet_example.csv](assets/samplesheet_example.csv).

| Column | Meaning |
|---|---|
| `sample` | Unique ID. Letters, digits, `.`, `_` and `-` only |
| `fastq_1` | Interleaved fastq.gz (if `fastq_2` is empty) or R1 (if `fastq_2` is given) |
| `fastq_2` | R2 fastq.gz (optional) |
| `cram` | Unaligned CRAM; use instead of `fastq_1`/`fastq_2` |

```csv
sample,fastq_1,fastq_2,cram
interleaved_sample,/path/to/interleaved.fastq.gz,,
paired_sample,/path/to/sample_R1.fastq.gz,/path/to/sample_R2.fastq.gz,
cram_sample,,,/path/to/sample.cram
```

Each row needs either `fastq_1` (plus optional `fastq_2`) or `cram`, never both. The header may
be in any order and extra columns are ignored. **Use full (absolute) paths.** A relative path is
resolved from the directory you launch Nextflow in, not from the samplesheet's location, so the
same sheet breaks if you run from somewhere else. `~` and `$HOME` are not expanded. All problems
in the sheet (bad IDs, duplicates, missing files, wrong extensions) are reported together before
anything runs.

### Globs (`--input`, `--input_paired`)

| Param | Accepts |
|---|---|
| `--input` | Interleaved `*.fastq.gz` and/or `*.cram`, told apart by extension |
| `--input_paired` | Separate-file pairs, e.g. `'data/*_{R1,R2}.fastq.gz'` |

Both take comma-separated patterns (commas inside `{}` are kept). Quote the patterns so the
shell doesn't expand them. Duplicate sample IDs are an error. For `--input_paired` the ID is the
wildcard part of the pattern, so `x_R1`/`x_R2` gives `x`.

### Test data

`test/` holds a small paired-end test sample (`Columbia_20240102_R1_test.fastq.gz` and
`..._R2_test.fastq.gz`) and `test/samplesheet.csv`. **The paths in that samplesheet are absolute
and specific to the machine it was written on, so you must change them to match where you cloned
the repo.** This one-liner writes a corrected copy with the right prefix (run it from the repo
root):

```bash
sed "s|/Users/rskantor/work/pwr_metav|$PWD|g" test/samplesheet.csv > my_test_samplesheet.csv
```

Then run with `--samplesheet my_test_samplesheet.csv`. If you cloned the repo to a different
location than the path above, check the copy with `cat my_test_samplesheet.csv`: both file
paths should point at real files.

## Parameters

Required (no defaults):

| Param | Meaning |
|---|---|
| `--samplesheet` or `--input`/`--input_paired` | Inputs, as above |
| `--deacon_index` | Path to a deacon minimizer index (`.idx`) |
| `--deacon_mode` | `deplete` (drop index hits, e.g. human + rRNA) or `enrich` (keep index hits) |
| `--esviritu_db` | Path to the EsViritu database directory (not needed with `--skip_esviritu`) |

Optional (defaults in [nextflow.config](nextflow.config)):

| Param | Default | Meaning |
|---|---|---|
| `--outdir` | `results` | Output directory |
| `--sourmash_ksize` | 31 | sourmash k-mer size |
| `--sourmash_scaled` | 50 | sourmash scaling factor |
| `--sourmash_workers` | unset | Parallel sketch workers. Unset = the task's CPUs (8 under `cluster`/`slurm_nomem`); `1` = no splitting |
| `--host_abs_threshold` | 2 | deacon: minimum distinct minimizer hits |
| `--host_rel_threshold` | 0.01 | deacon: minimum proportion of minimizer hits |
| `--entropy` | 0.6 | bbduk entropy cutoff |
| `--clumpify_tmpdir` | unset (`/l/ssd` under `cluster`) | Clumpify temp space, e.g. node-local SSD. Each task makes a private subdirectory and removes it on exit. Unset = the task directory |
| `--compress_intermediates` | `true` | `false` writes plain fastq between steps: no gzip cost, about 4-5x the disk. The final reads are always gzipped |
| `--publish_reads_mode` | `link` | How the final reads reach `--outdir`: `link` (a hard link: nothing is copied, so nothing can be truncated and it takes no extra space or time) or `copy`. `link` needs `--outdir` on the same filesystem as the work directory; the run checks this at startup and stops with a message if not, and then you pass `--publish_reads_mode copy`. The link survives `--cleanup_work`. See the caveats below |
| `--cleanup_work` | `true` | Delete the work directory after a **successful** run (Nextflow's built-in `cleanup`). `false` keeps every intermediate and allows `-resume` after success |
| `--max_memory` | `128 GB` | Cap for per-task memory requests, including retries |
| `--max_time` | `24 h` | Cap for per-task time requests, including retries |
| `--clumpify_memory` | `16 GB` | Memory for clumpify. Requested from SLURM, or, when none is requested, 80% of it becomes the Java heap. Scales with read count. The `slurm_nomem` and `cluster` profiles set `1500 GB` |
| `--jvm_mem_gb` | 16 | bbduk Java heap (GB) when no memory is requested (`slurm_nomem`, `cluster`) |
| `--skip_esviritu` | false | Skip EsViritu |
| `--skip_sourmash` | false | Skip Sourmash |

Extra tool arguments can be added per process in your own config with `ext.args`, for example
`process { withName: 'FASTP' { ext.args = '--cut_tail' } }`.

## Outputs

Under `--outdir`:

| Path | Contents |
|---|---|
| `reads/` | `<sample>.filtered.interleaved.fastq.gz`: final reads after deplete, dedup and entropy filter |
| `sourmash/` | `<sample>.trimmed.*.sig.gz` (undepleted) and `<sample>.final.*.sig.gz`, named `…sourmash.query_metagenome.k<k>.scaled<s>.abund.sig.gz` |
| `esviritu/` | `<sample>_esviritu/`: EsViritu results |
| `fastp/` | fastp JSON and HTML reports |
| `deacon/` | deacon JSON summaries |
| `logs/` | clumpify and bbduk logs |
| `summary/read_counts.tsv` | Reads, bases, mean length and counting time after each step, per sample |
| `pipeline_info/trace.tsv` | Nextflow trace: per-task timing, CPU and memory |

**Publishing is strict.** Every output is published with `failOnError: true`, so a failed copy (full disk,
quota, storage error) stops the run instead of only logging a warning. A failed run keeps its work
directory, so you can fix the problem and `-resume`. Nextflow's default is to warn and carry on, which
once left truncated final-read files in `reads/` while the run reported success.

**Hard links (`--publish_reads_mode link`): what to know.** A link is a second name for the same data,
not a second copy. So: (1) it cannot cross filesystems, or Lustre project-quota boundaries on some
sites; (2) the file keeps the owner, group and permissions it had in the work directory, rather than
inheriting them from `--outdir`, which matters in shared group directories; (3) there is no
redundancy: if the filesystem loses the data, both names are gone, and with `--cleanup_work false`,
writing into one name in place changes the other too, which can silently corrupt a later `-resume`;
(4) copying `reads/` elsewhere, for example with `cp -r` or `rsync`, makes real copies, as expected. Use
`copy` when the outputs must live on separate, durable storage.

**Checking the final reads.** Counts in `read_counts.tsv` come from the tools' own reports, so they
do not prove the published files are intact. To test every file (run on a compute node; it decompresses
each one):

```bash
ls <outdir>/reads/*.filtered.interleaved.fastq.gz | xargs -P 16 -I{} sh -c 'pigz -t {} 2>/dev/null || echo BAD {}'
```

`read_counts.tsv` columns are `sample, step, stage, reads, bases, mean_len, stats_seconds`, with stages
`raw, trimmed, depleted` (or `enriched`), `deduped, filtered`. Counts are individual reads, so
a read pair counts as 2. Every stage is counted from the tool's own report, so nothing is re-read: `raw` and `trimmed`
from fastp's JSON, `depleted` from deacon's JSON, `deduped` from clumpify's log, and `filtered`
from bbduk's log. `stats_seconds` is then 0. If a report can't be parsed, that stage falls back to
`seqkit stats -T` and `stats_seconds` is the wall time of that count.

`pipeline_info/trace.tsv` has per-task timing and resource use (`realtime`, `%cpu`, `peak_rss`,
`rchar`/`wchar`, and so on). Compare `realtime` with `stats_seconds` to see how much of a step
is spent on read counting.

## Profiles and resources

| Profile | Use |
|---|---|
| `local` | Run all processes on the current machine |
| `slurm` | SLURM, with `--mem` requested per task (the normal case) |
| `cluster` | 128-CPU / ~2 TB nodes, 24 h limit, one job per node (`--exclusive`, no `--mem`), per-label CPUs 8 / 64 / 128. Clumpify temp space on the node-local SSD (`/l/ssd`) |
| `slurm_nomem` | Same rules as `cluster`, for a cluster that doesn't list memory (an explicit `--mem` breaks submission) and has no node-local SSD: clumpify temp files go to the task directory unless you pass `--clumpify_tmpdir` |
| `pixi` | Activates this project's pixi environment inside every task. Add it to a SLURM profile, e.g. `-profile slurm,pixi` |
| `test` | Small resource limits (2 CPUs, 4 GB) for running on test data. Combine, e.g. `-profile test,local` |

Use **one** of `slurm`, `slurm_nomem` or `cluster`. All three share
[conf/slurm.config](conf/slurm.config) (executor, queue size, `-N 1`); `cluster` and `slurm_nomem`
also share [conf/slurm_exclusive.config](conf/slurm_exclusive.config). Time limits come from the
per-label `time` directive, so no `-t` is set in the cluster options.

Resources are set by label in [conf/base.config](conf/base.config) (`process_low`,
`process_medium`, `process_high`). Memory and time scale with the retry attempt but are capped
by `--max_memory` (default `128 GB`) and `--max_time` (default `24 h`), so a retry never asks for
more than the cluster allows. The deacon index is large (several GB), so `process_high` needs
enough memory to load it.

**Very large samples.** Clumpify is the memory-hungry step: its footprint grows with the number of
reads. `--clumpify_memory` sets it (requested from SLURM, or, when no memory is requested, 80% of
it becomes the Java heap). `cluster` and `slurm_nomem` assume ~2 TB nodes and set
`--clumpify_memory 1500 GB` (a ~1.2 TB heap) and `--max_memory 1900 GB`, and ask every task for
the full `--max_time`. bbduk streams reads, so it keeps a small heap (`--jvm_mem_gb`, default
16). Override any of these on the command line, e.g. `--clumpify_memory '1000 GB'`.

fastp is limited to 16 threads and writes its interleaved output through a single stream, which
is compressed with `pigz` (parallel gzip) so compression doesn't throttle it. `--compress_intermediates
false` writes plain fastq instead, which is faster still but needs about 4-5x the disk.

**pigz and bbmap.** With `pigz` in the environment, bbmap (clumpify and bbduk) uses it
automatically for gzip input and output. If you ever see bbmap errors on gzip files, turn that off in
your own config:

```groovy
process { withName: 'CLUMPIFY_DEDUP|BBDUK_ENTROPY' { ext.args = 'pigz=f unpigz=f' } }
```

**Intermediates and disk.** Every step writes a new copy of the reads, and all of them are kept
until the run finishes, so the work directory holds about five copies of the reads (gzipped by
default). When the run **succeeds**, Nextflow's built-in `cleanup` deletes the whole work
directory (`--cleanup_work`, default `true`); the results in `--outdir` are copies and stay. A
**failed** run keeps its work directory, so `-resume` works after a failure. Pass
`--cleanup_work false` to keep everything after a successful run too, for example to inspect task
scripts (`.command.run`, `.command.sh`) or to re-run with `-resume`.

**Environment on compute nodes.** Run Nextflow as `pixi run nextflow run ...`; jobs normally
inherit that environment. If your cluster doesn't pass the environment to compute nodes, add the
`pixi` profile. It needs `pixi` on the compute nodes' PATH and this repo on shared storage.

### Checking a SLURM setup

[test/slurm_check.sh](test/slurm_check.sh) runs the pipeline on a small samplesheet under each
SLURM profile and checks what Nextflow actually submitted (`--mem` present or absent, `-N 1`,
`--exclusive`, CPUs per label, a single time limit, the pixi hook), then prints `sacct`
accounting. Run it on a login node:

```bash
test/slurm_check.sh -s samplesheet.csv -i /path/to/index.idx -e /path/to/esviritu_DB \
    -p "slurm slurm_nomem cluster" -x pixi
```

The script passes `--cleanup_work false` so the work directories are still there to inspect.

## Repository layout

```
main.nf                          entry point: parameter checks, then calls the two workflows
subworkflows/local/parse_input.nf  samplesheet / glob parsing and validation
workflows/read_preprocess.nf     the pipeline, in step order
modules/local/*.nf               one process per tool
bin/                             helper scripts, on PATH inside processes: read_stats.sh (seqkit counts),
                                 fastp_stats.py and tool_stats.py (counts from tool reports),
                                 fastq_fanout.py (splits a FASTQ stream across workers)
conf/                            base resources, SLURM settings (slurm.config, slurm_exclusive.config), per-process publishing, profiles
test/slurm_check.sh              checks the resources submitted under each SLURM profile
nextflow.config                  parameters and profiles
pixi.toml, pixi.lock             software environment
assets/                          example samplesheet
```

Reading order for a newcomer: `main.nf`, then `workflows/read_preprocess.nf`, then the module
for the tool you care about.

## Notes

- EsViritu 1.3.3 breaks with polars 2.0, so `pixi.toml` pins `polars<2`. Revisit when EsViritu
  is updated.
- bbduk misread clumpify's separate multi-member R1/R2 gz files ("List size mismatch"), which is
  one reason reads are kept interleaved end to end.
- CRAM conversion uses `samtools fastq -N`, so read names get `/1` and `/2` suffixes like fastq
  inputs.

**Parallel sourmash sketch.** `sourmash scripts singlesketch` runs on one thread, which on very large
samples takes hours. Each sketch task therefore decompresses the reads once, splits them in
whole-FASTQ-record blocks across `--sourmash_workers` workers ([bin/fastq_fanout.py](bin/fastq_fanout.py)),
sketches each share, and merges the partial signatures with `sourmash sig merge`. Merging abundance
sketches sums the abundances, so the result has the same hashes and abundances as a single-pass
sketch (checked on test data). Two things to watch: each worker holds its own partial sketch, so
memory grows with the number of workers, and decompression (one `pigz -dc`) may become the
limit, so more workers than about 6 to 8 may not help. On the plain `slurm` profile, where memory is
requested per task, the default `process_low` request is small; raise it for large samples.

## Planned

- Optional cleanup after each sample, instead of after the whole samplesheet finishes. Today
  `--cleanup_work` deletes the work directory only after a fully successful run, so intermediates for
  all samples accumulate until then (see "Intermediates and disk"). Running the samplesheet in
  batches is the workaround for now.
- More HPC tuning (SLURM queues, node-local scratch)
- Optional classifiers run separately (Centrifuger, GOTTCHA2); Centrifuger batch mode is only
  available for separate paired files, so it might benefit from a de-interleaving step
