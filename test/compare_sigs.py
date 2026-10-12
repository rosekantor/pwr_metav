#!/usr/bin/env python3
"""Check that two sourmash abundance signatures hold the same hashes and abundances.

Usage: pixi run python -I test/compare_sigs.py old.sig.gz new.sig.gz

Built for comparing a sketch from one pass with one built from parallel workers and merged,
but works for any two signatures. It uses sourmash's native routines and never builds a
Python dict of hashes, so it is safe on signatures with tens of millions of hashes.
Identical means: same parameters, same hash set, same total abundance, and cosine (angular)
similarity of 1 between the abundance vectors (equal totals plus cosine 1 means the vectors
are equal). Exit code 0 if identical, 1 if not.
"""
import sys

import sourmash


def load(path):
    sigs = list(sourmash.load_file_as_signatures(path))
    if len(sigs) != 1:
        sys.exit(f"{path}: expected 1 signature, found {len(sigs)}")
    return sigs[0]


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    a, b = load(sys.argv[1]), load(sys.argv[2])
    ma, mb = a.minhash, b.minhash

    inter, union = ma.intersection_and_union_size(mb)
    sum_a, sum_b = ma.sum_abundances, mb.sum_abundances
    angular = ma.angular_similarity(mb)

    rows = [
        ("ksize", ma.ksize, mb.ksize, ma.ksize == mb.ksize),
        ("scaled", ma.scaled, mb.scaled, ma.scaled == mb.scaled),
        ("tracks abundance", ma.track_abundance, mb.track_abundance,
         ma.track_abundance and mb.track_abundance),
        ("number of hashes", len(ma), len(mb), len(ma) == len(mb)),
        ("hashes in common / union", inter, union, inter == union == len(ma) == len(mb)),
        ("total abundance", sum_a, sum_b, sum_a == sum_b),
        ("angular similarity (want 1)", f"{angular:.12f}", "", abs(angular - 1.0) < 1e-9),
    ]
    ok = True
    for name, x, y, good in rows:
        ok &= bool(good)
        print(f"  {'OK ' if good else 'DIFF'}  {name:30} {x}   {y}")
    print("IDENTICAL" if ok else "DIFFERENT")
    sys.exit(0 if ok else 1)


main()
