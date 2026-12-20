#!/usr/bin/env python
"""
Write a readable subset of the pegRNA design columns.

The design tables carry 46-48 columns. Most of them are intermediates
(the PBS/RT template coordinates), per-vector cloning oligos, or the same
sequence in three forms, and they bury the handful of columns that actually
describe a pegRNA. This writes those out in a fixed, grouped order.

It is a pure projection: no value is recomputed, no row is added, dropped or
reordered. The input table remains the complete record -- in particular it is
what tests/run_regression.sh compares byte-for-byte against the published 2021
design, so the full files must never be trimmed in place.

    python CoreColumns.py --in pegRNAs.full.tsv --out pegRNAs.full.core.tsv

Columns absent from the input are skipped, so the same list serves stage 03
(pegRNAs.*) and stage 04 (Variants.*, which adds `source` and `priority`).
"""

import argparse
import sys

import pandas as pd

## Grouped in reading order: what the pegRNA targets, where it nicks, what it
## encodes, then the sequences you order. Keep the names identical to the full
## table so the two can be joined and so there is only one vocabulary to learn.
CORE_COLUMNS = [
    # --- identity and target variant ---
    "pegID",
    "variantName",
    "chr",
    "variantStart",
    "variantEnd",
    "ref",
    "alt",
    "region",
    # --- spacer and nick ---
    "guideStrand",
    "guideStart",
    "guideEnd",
    "spacer",
    "editPositionRelativeToNick0Based",  # nick-to-edit distance
    "editOverlapsPam",
    # --- primer binding site ---
    "primerBindingSite",
    "pbsLength",
    "pbsGCpct",
    # --- reverse transcriptase template ---
    "rtTemplate",
    "rtTemplateLength",
    "rtLengthPastEdit",
    "rtGCpct",
    # --- quality flags ---
    "uuCount",
    "warningFlapEndsInG",
    # --- sequences to order ---
    "pegRNASequence",  # spacer + scaffold + RT template + PBS
    "CoreOligo",       # the above with the cloning handles
    # --- stage 04 only: which design the pegRNA came from ---
    "source",
    "priority",
]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="infile", required=True, help="full design table (TSV)")
    ap.add_argument("--out", dest="outfile", required=True, help="output TSV")
    args = ap.parse_args(argv)

    df = pd.read_csv(args.infile, sep="\t", dtype=str, keep_default_na=False)

    keep = [c for c in CORE_COLUMNS if c in df.columns]
    if not keep:
        sys.exit("ERROR: none of the core columns are present in {}.\n"
                 "Found: {}".format(args.infile, ", ".join(df.columns)))

    missing = [c for c in CORE_COLUMNS if c not in df.columns]
    if missing:
        ## Expected for stage 03 (no source/priority); worth seeing in the log.
        sys.stderr.write("[CoreColumns] not present, skipped: {}\n".format(", ".join(missing)))

    df[keep].to_csv(args.outfile, sep="\t", header=True, index=False)
    sys.stderr.write("[CoreColumns] {} -> {} ({} rows, {} of {} columns)\n".format(
        args.infile, args.outfile, len(df), len(keep), len(df.columns)))


if __name__ == "__main__":
    main()
