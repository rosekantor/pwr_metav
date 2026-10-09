#!/usr/bin/env bash
# Runs the pipeline under each SLURM profile on a real SLURM cluster and checks the
# resource requests Nextflow actually submitted (the #SBATCH header of every task's
# .command.run), then prints sacct accounting for the jobs.
#
# Usage (from the repo root, on a SLURM login node, with pixi installed):
#   test/slurm_check.sh -s samplesheet.csv -i /path/deacon.idx -e /path/esviritu_DB \
#       [-p "slurm slurm_nomem cluster"] [-x pixi] [-o slurm_check_out]
#
#   -s  samplesheet (small test data; the whole pipeline runs once per profile)
#   -i  deacon index        -e  EsViritu DB (omit to skip EsViritu)
#   -p  space-separated profiles to test (default: all three)
#   -x  extra profile added to each run, e.g. pixi (see the README)
#   -o  output root (default: slurm_check_out); each profile gets <root>/<profile>/
#   -n  dry run: print the commands only
#
# Checks per profile:
#   slurm        every task: --mem present, -N 1, cpus 2/8/16 by label, exactly one time limit
#   slurm_nomem  NO --mem, --exclusive and -N 1 on every task, cpus 8/64/128 by label (same
#   cluster      rules; cluster additionally uses /l/ssd/tmp for clumpify temp space)
#   Also reports the clumpify temp dir actually used, and whether intermediates were deleted
#   (cluster/slurm_nomem delete them as they go, so only the final reads should remain).
#   with -x pixi: every .command.run contains the pixi shell-hook line
#   also prints the Java heap given to clumpify and bbduk (clumpify should be ~80% of
#   --clumpify_memory under slurm_nomem/cluster, e.g. -Xmx1200g)
# Exits non-zero if any check fails.
set -uo pipefail

PROFILES="slurm slurm_nomem cluster"; OUT=slurm_check_out; EXTRA=""; DRY=0; SHEET=""; IDX=""; ESV=""
while getopts "s:i:e:p:x:o:n" o; do
  case $o in
    s) SHEET=$OPTARG;; i) IDX=$OPTARG;; e) ESV=$OPTARG;; p) PROFILES=$OPTARG;;
    x) EXTRA=$OPTARG;; o) OUT=$OPTARG;; n) DRY=1;;
    *) sed -n '2,25p' "$0"; exit 2;;
  esac
done
[[ -n $SHEET && -n $IDX ]] || { sed -n '2,25p' "$0"; exit 2; }
command -v sbatch >/dev/null || { echo "sbatch not found: run this on a SLURM login node"; exit 2; }

fail=0
check() {  # check <profile> <task> <description> <0|1 ok>
  if [[ $4 -eq 1 ]]; then printf '  PASS  %-32s %s\n' "$2" "$3"
  else printf '  FAIL  %-32s %s\n' "$2" "$3"; fail=1; fi
}

for prof in $PROFILES; do
  echo; echo "################ profile: $prof${EXTRA:+,$EXTRA}"
  dir="$OUT/$prof"
  cmd=(pixi run nextflow run . -profile "$prof${EXTRA:+,$EXTRA}"
       --samplesheet "$SHEET" --deacon_index "$IDX" --deacon_mode deplete
       --outdir "$dir/results" -work-dir "$dir/work")
  if [[ -n $ESV ]]; then cmd+=(--esviritu_db "$ESV"); else cmd+=(--skip_esviritu); fi
  printf '%q ' "${cmd[@]}"; echo
  (( DRY )) && continue
  mkdir -p "$dir"
  "${cmd[@]}" > "$dir/nextflow.stdout" 2>&1
  rc=$?
  if [[ $rc -ne 0 ]]; then echo "  FAIL  pipeline exited $rc (see $dir/nextflow.stdout)"; fail=1; continue; fi

  trace="$dir/results/pipeline_info/trace.tsv"
  [[ -s $trace ]] || { echo "  FAIL  no trace file at $trace"; fail=1; continue; }

  # trace columns: find workdir / name / native_id by header
  while IFS=$'\t' read -r name wd; do
    script="$wd/.command.run"
    [[ -f $script ]] || { check "$prof" "$name" "missing $script" 0; continue; }
    hdr=$(grep '^#SBATCH' "$script")
    short=${name#*:}; short=${short%% *}

    has_mem=$(grep -cE '^#SBATCH (--mem|--mem-per-cpu)' <<<"$hdr")
    n_time=$(grep -cE '^#SBATCH (-t|--time)' <<<"$hdr")
    has_N1=$(grep -cE '^#SBATCH -N 1$' <<<"$hdr")
    has_excl=$(grep -cE '^#SBATCH --exclusive' <<<"$hdr")
    cpus=$(sed -nE 's/^#SBATCH (-c|--cpus-per-task)[ =]([0-9]+).*/\2/p' <<<"$hdr" | head -1)

    case $short in
      SKETCH_*) label=low;;
      DEACON_FILTER) label=high;;
      *) label=medium;;
    esac
    if [[ $prof == cluster || $prof == slurm_nomem ]]; then
      case $label in low) want=8;; medium) want=64;; high) want=128;; esac
    else
      case $label in low) want=2;; medium) want=8;; high) want=16;; esac
    fi

    [[ $n_time -eq 1 ]] && check "$prof" "$name" "one time limit" 1 || check "$prof" "$name" "time limit lines: $n_time (want 1)" 0
    [[ $has_N1 -eq 1 ]] && check "$prof" "$name" "-N 1" 1 || check "$prof" "$name" "-N 1 missing" 0
    [[ ${cpus:-0} -eq $want ]] && check "$prof" "$name" "cpus=$cpus" 1 || check "$prof" "$name" "cpus=${cpus:-none} (want $want for $label)" 0
    if [[ $prof == slurm ]]; then
      [[ $has_mem -ge 1 ]] && check "$prof" "$name" "--mem requested" 1 || check "$prof" "$name" "--mem missing" 0
    else
      [[ $has_mem -eq 0 ]] && check "$prof" "$name" "no --mem" 1 || check "$prof" "$name" "--mem present (should be omitted)" 0
    fi
    if [[ $prof == cluster || $prof == slurm_nomem ]]; then
      [[ $has_excl -ge 1 ]] && check "$prof" "$name" "--exclusive" 1 || check "$prof" "$name" "--exclusive missing" 0
    fi
    case $short in
      CLUMPIFY_DEDUP|BBDUK_ENTROPY)
        heap=$(grep -oE -m1 '\-Xmx[0-9]+g' "$wd/.command.sh" | head -1)
        printf '  INFO  %-32s java heap %s\n' "$name" "${heap:-not found}"
        if [[ $short == CLUMPIFY_DEDUP ]]; then
          tmpd=$(grep -oE -m1 'mktemp -d [^ ]+' "$wd/.command.sh" | head -1)
          printf '  INFO  %-32s clumpify temp: %s\n' "$name" "${tmpd:-default (task directory)}"
        fi;;
    esac
    if [[ $EXTRA == *pixi* ]]; then
      grep -q 'pixi shell-hook' "$script" && check "$prof" "$name" "pixi shell-hook in script" 1 || check "$prof" "$name" "pixi shell-hook missing" 0
    fi
  done < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="name")n=i; if($i=="workdir")w=i}; next} {print $n "\t" $w}' "$trace")

  # intermediates: with cleanup on (cluster, slurm_nomem) the work dir should hold no fastq(.gz)
  # except the final reads and the original inputs' links
  if [[ $prof == cluster || $prof == slurm_nomem ]]; then
    left=$(find "$dir/work" -type f \( -name '*.trimmed.interleaved.fastq*' -o -name '*.deduped.interleaved.fastq*' \
           -o -name '*.depleted.interleaved.fastq*' -o -name '*.enriched.interleaved.fastq*' \) 2>/dev/null | wc -l)
    [[ $left -eq 0 ]] && check "$prof" "(work dir)" "intermediate fastq all cleaned up" 1 || check "$prof" "(work dir)" "$left intermediate fastq file(s) still present" 0
  fi

  # accounting for the jobs this run submitted
  ids=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="native_id") c=i; next} c && $c!="-" && $c!="" {print $c}' "$trace" | paste -sd, -)
  if [[ -n $ids ]] && command -v sacct >/dev/null; then
    echo "  sacct (ReqMem/AllocCPUS/MaxRSS as the scheduler recorded them):"
    sacct -j "$ids" -X --format=JobID,JobName%28,Partition,ReqMem,AllocCPUS,Elapsed,State 2>&1 | sed 's/^/    /'
    sacct -j "$ids" --format=JobID,MaxRSS -n 2>/dev/null | awk '$2!=""' | sed 's/^/    maxrss /' | head -20
  fi
done

echo
if (( fail )); then echo "RESULT: FAIL (see lines above)"; exit 1; else echo "RESULT: all checks passed"; fi
