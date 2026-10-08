#!/usr/bin/env bash
# Usage: read_stats.sh <sample> <step_number> <stage> <threads> <fastx...|->
# Prints one TSV row (no header): sample, step, stage, reads, bases, mean_len, stats_seconds.
# Counts are totals across all given files, so R1+R2 together = reads in both mates.
# stats_seconds is the wall time spent counting (whole seconds), to compare against the
# task's realtime in the Nextflow trace.
set -euo pipefail
sample=$1; step=$2; stage=$3; threads=$4; shift 4
start=$(date +%s)
row=$(seqkit stats -T -j "$threads" "$@" \
  | awk -F'\t' -v s="$sample" -v i="$step" -v g="$stage" \
      'NR>1 { n+=$4; b+=$5 } END { printf "%s\t%s\t%s\t%d\t%d\t%.1f", s, i, g, n, b, (n ? b/n : 0) }')
printf '%s\t%d\n' "$row" $(( $(date +%s) - start ))
