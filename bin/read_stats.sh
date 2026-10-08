#!/usr/bin/env bash
# Usage: read_stats.sh <sample> <step_number> <stage> <threads> <fastx...|->
# Prints one TSV row (no header): sample, step, stage, reads, bases, mean_len.
# Counts are totals across all given files, so R1+R2 together = reads in both mates.
set -euo pipefail
sample=$1; step=$2; stage=$3; threads=$4; shift 4
seqkit stats -T -j "$threads" "$@" \
  | awk -F'\t' -v s="$sample" -v i="$step" -v g="$stage" \
      'NR>1 { n+=$4; b+=$5 } END { printf "%s\t%s\t%s\t%d\t%d\t%.1f\n", s, i, g, n, b, (n ? b/n : 0) }'
