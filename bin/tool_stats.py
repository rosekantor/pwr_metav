#!/usr/bin/env python3
"""Write one read-count row from a tool's own report, so the reads need not be re-read.

Usage: tool_stats.py <sample> <step> <stage> <kind> <report_file>
  kind: deacon_json   deacon --summary JSON   (seqs_out, bp_out)
        clumpify_log  clumpify stderr log     ("Reads Out:", "Bases Out:")
        bbduk_log     bbduk stderr log        ("Result: N reads ... M bases")

Prints a TSV row (sample, step, stage, reads, bases, mean_len, stats_seconds) like
read_stats.sh; stats_seconds is 0 because nothing is re-read. Exits 1 with a message on
stderr if the counts cannot be found, so the caller can fall back to read_stats.sh.
Counts are of individual reads (a pair counts as 2), matching seqkit stats.
"""
import json
import re
import sys


def parse(kind, path):
    text = open(path).read()
    if kind == "deacon_json":
        d = json.loads(text)
        return int(d["seqs_out"]), int(d["bp_out"])
    if kind == "clumpify_log":
        reads = re.search(r"^Reads Out:\s+(\d+)", text, re.M)
        bases = re.search(r"^Bases Out:\s+(\d+)", text, re.M)
        return int(reads.group(1)), int(bases.group(1))
    if kind == "bbduk_log":
        m = re.search(r"^Result:\s+(\d+) reads\b.*?(\d+) bases", text, re.M)
        return int(m.group(1)), int(m.group(2))
    raise ValueError(f"unknown kind {kind}")


def main():
    sample, step, stage, kind, path = sys.argv[1:6]
    try:
        reads, bases = parse(kind, path)
    except Exception as err:  # missing file, missing keys, no regex match
        sys.exit(f"tool_stats.py: cannot read counts from {path} ({kind}): {err!r}")
    mean = bases / reads if reads else 0.0
    print(f"{sample}\t{step}\t{stage}\t{reads}\t{bases}\t{mean:.1f}\t0")


main()
