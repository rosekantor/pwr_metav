#!/usr/bin/env python3
"""Check that two sourmash abundance signatures hold the same hashes and abundances.

Usage: pixi run python -I test/compare_sigs.py old.sig.gz new.sig.gz [--quick]

Built for comparing a sketch made in one pass with one built from parallel workers and merged,
but works for any two signatures. Exit code 0 if identical, 1 if not.

Decisive check: for every hash, the abundances are compared exactly. This loads both
signatures into Python dicts, so it needs memory in proportion to the number of hashes (roughly
60 to 100 GB for two signatures of ~230 million hashes): run it on a compute node, not a login node.
`--quick` skips that and uses only the native summary checks below, which are fast but cannot
prove identity.

Summary checks (always run): parameters, number of hashes, hash overlap, total abundance.
Angular similarity is printed for information only. It is 1 - (2/pi)*acos(cosine), and acos
magnifies rounding: identical vectors can score 1 - 1e-8, so it is not a pass/fail test.
"""
import sys

import sourmash


def load(path):
    sigs = list(sourmash.load_file_as_signatures(path))
    if len(sigs) != 1:
        sys.exit(f"{path}: expected 1 signature, found {len(sigs)}")
    return sigs[0]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    quick = "--quick" in sys.argv[1:]
    if len(args) != 2:
        sys.exit(__doc__)
    ma, mb = load(args[0]).minhash, load(args[1]).minhash

    inter, union = ma.intersection_and_union_size(mb)
    sum_a, sum_b = ma.sum_abundances, mb.sum_abundances
    rows = [
        ("ksize", ma.ksize, mb.ksize, ma.ksize == mb.ksize),
        ("scaled", ma.scaled, mb.scaled, ma.scaled == mb.scaled),
        ("tracks abundance", ma.track_abundance, mb.track_abundance,
         ma.track_abundance and mb.track_abundance),
        ("number of hashes", len(ma), len(mb), len(ma) == len(mb)),
        ("hashes in common / union", inter, union, inter == union == len(ma) == len(mb)),
        ("total abundance", sum_a, sum_b, sum_a == sum_b),
    ]
    ok = True
    for name, x, y, good in rows:
        ok &= bool(good)
        print(f"  {'OK ' if good else 'DIFF'}  {name:34} {x}   {y}")
    print(f"  info  angular similarity (not a test){'':8} {ma.angular_similarity(mb):.12f}")

    if quick:
        print("QUICK MODE: per-hash abundances were not compared")
        print("SUMMARY CHECKS PASSED" if ok else "DIFFERENT")
        sys.exit(0 if ok else 1)

    a, b = ma.hashes, mb.hashes   # each access builds a dict: read once
    different = sum(1 for h, v in a.items() if b.get(h) != v)
    only_b = sum(1 for h in b if h not in a)
    good = different == 0 and only_b == 0
    ok &= good
    print(f"  {'OK ' if good else 'DIFF'}  {'hashes with different abundance':34} {different}   (only in 2nd: {only_b})")
    print("IDENTICAL" if ok else "DIFFERENT")
    sys.exit(0 if ok else 1)


main()
