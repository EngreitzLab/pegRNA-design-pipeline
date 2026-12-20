#!/usr/bin/env python
"""Compare a PPIF pipeline run against the committed expected output.

    python tests/check_ppif_reproduction.py [results_dir]

Checks stage 02 (the 208 spacers) and stage 04 (the chosen pegRNAs).
"""

from __future__ import print_function

import csv
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXPECTED = os.path.join(REPO, "tests", "data", "PPIF_tiling", "expected")


def read_tsv(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check_guides(results):
    """Stage 02: the same 208 spacers, with scores on the same side of the filter.

    Scores themselves are allowed to drift: the expected table was scored
    against the whole genome, and --test-chr10 shifts them slightly.
    """
    got_path = os.path.join(results, "02_GuideDesign", "designGuides.txt")
    key = lambda r: (r["locus"], r["GuideSequenceWithPAM"], r["strand"])
    exp = {key(r): float(r["score"]) for r in read_tsv(os.path.join(EXPECTED, "designGuides.txt"))}
    got = {key(r): float(r["score"]) for r in read_tsv(got_path)}

    print("Stage 02 - spacer design")
    print("  %-34s expected %d, got %d" % ("spacers", len(exp), len(got)))
    if set(exp) != set(got):
        print("  FAIL: spacer set differs (%d only in expected, %d only in output)"
              % (len(set(exp) - set(got)), len(set(got) - set(exp))))
        return False

    deltas = [abs(exp[k] - got[k]) for k in exp]
    crossed = sum((exp[k] > 50) != (got[k] > 50) for k in exp)
    print("  %-34s max %.2e, mean %.2e" % ("score drift", max(deltas), sum(deltas) / len(deltas)))
    print("  %-34s %d" % ("guides crossing the >50 filter", crossed))
    if crossed:
        print("  FAIL: score drift changed which guides pass the filter")
        return False
    print("  identical spacer set (%d spacers)" % len(got))
    return True


def check_variants(results):
    """Stage 04: the RT30 rows must match the expected table exactly.

    The expected table is the RT30 pass alone, so the RT50 and RT50Lenient
    rows that the cascade adds have nothing to compare against.
    """
    exp = read_tsv(os.path.join(EXPECTED, "Variants.closest.tsv"))
    allrows = read_tsv(os.path.join(results, "04_SelectPegRNAs", "Variants.full.tsv"))
    got = [r for r in allrows if r["source"].endswith("RT30.full.tsv")]

    print("Stage 04 - selected pegRNAs")
    sources = {}
    for row in allrows:
        sources[os.path.basename(row["source"])] = sources.get(os.path.basename(row["source"]), 0) + 1
    print("  %-34s %d (%s)" % ("total pegRNAs", len(allrows),
                               ", ".join("%s from %s" % (n, s) for s, n in sorted(sources.items()))))
    print("  %-34s expected %d, got %d" % ("RT30 rows", len(exp), len(got)))
    if len(exp) != len(got):
        return False

    if [r["variantName"] for r in exp] != [r["variantName"] for r in got]:
        print("  FAIL: different variants, or a different order")
        return False

    cols = [c for c in exp[0] if c in got[0] and c != "source"]
    bad = [(c, n) for c in cols
           for n in [sum(a[c] != b[c] for a, b in zip(exp, got))] if n]
    if bad:
        for col, n in bad:
            print("  FAIL: column %r differs in %d rows" % (col, n))
        return False
    print("  identical (%d pegRNAs, %d columns)" % (len(got), len(cols)))
    return True


def main():
    results = sys.argv[1] if len(sys.argv) > 1 else "results_ppif"
    if not os.path.isdir(results):
        sys.exit("No such results directory: %s" % results)

    ok = check_guides(results)
    print()
    ok = check_variants(results) and ok
    print()
    print("PPIF reproduction: %s" % ("OK" if ok else "MISMATCH"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
