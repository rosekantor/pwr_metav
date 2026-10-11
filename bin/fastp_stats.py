#!/usr/bin/env python3
"""Write the raw and trimmed read-count rows from a fastp JSON report.

Usage: fastp_stats.py <sample> <fastp.json> <raw_out.tsv> <trimmed_out.tsv>

Each output is one TSV row with the same columns as read_stats.sh (sample, step, stage,
reads, bases, mean_len, stats_seconds). fastp already counts every read, so this avoids
re-reading the fastq. For paired input, total_reads counts both mates, matching seqkit stats.
stats_seconds is 0 because nothing is re-read.
"""
import json
import sys

sample, json_path, raw_out, trimmed_out = sys.argv[1:5]
with open(json_path) as fh:
    summary = json.load(fh)["summary"]

for step, stage, key, out in (
    (1, "raw", "before_filtering", raw_out),
    (2, "trimmed", "after_filtering", trimmed_out),
):
    reads = int(summary[key]["total_reads"])
    bases = int(summary[key]["total_bases"])
    mean = bases / reads if reads else 0.0
    with open(out, "w") as fh:
        fh.write(f"{sample}\t{step}\t{stage}\t{reads}\t{bases}\t{mean:.1f}\t0\n")
