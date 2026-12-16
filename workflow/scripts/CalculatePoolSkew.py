#!/usr/bin/env python
"""
Pool skew QC: read counts of pegRNAs/oligos in a synthesised or cloned pool.

    skew ratio = 90th percentile count / 10th percentile count

A perfectly uniform pool has skew 1.0; the usual rule of thumb is that < 10
is good for a plasmid library.

Input is the counts file produced from an alignment BAM by

    samtools view aligned.bam | cut -f3 | sort | uniq -c \\
      | tr -s ' ' '\\t' | cut -f2-3 | sort -nr > sample.count.txt

i.e. two columns, `<count><TAB><name>`, no header, where unaligned reads are
collected under the name `*`.

Why --design matters
--------------------
That counts file only lists oligos with at least one read. Oligos that dropped
out entirely are simply absent, so a skew computed from the file alone is taken
over *detected* oligos only and is optimistically biased -- sometimes badly, if
dropout is high.

Passing --design (the stage-05 pool design table, or any file listing the
intended oligo IDs) zero-fills the missing oligos, so the reported skew and
percentiles describe the pool you ordered rather than the subset you recovered.
Both numbers are reported when a design is supplied.

Why --subpool-column matters
----------------------------
A pool is usually ordered as several subpools, each with its own PCR primer
pair, and each sequencing sample amplifies ONE of them. A skew taken over the
whole design table therefore mixes the subpool you amplified with the ones you
did not, and reports a catastrophic-looking number for a perfectly good pool.

On the published PPIF sample P153, the whole-pool number is skew = inf
(228 of 1988 oligos "undetected"), while the two subpools actually amplified
are skew 2.60 and 8.94 with zero dropout. The subpool is the unit that means
something. Pass --subpool-column to get one row per subpool.
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd

## Label used in the `subpool` column for the row covering the entire design.
POOL_LEVEL = "__ALL__"


def parseargs():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--counts", required=True, nargs="+",
                   help="One or more '<count><TAB><name>' files, one per sample.")
    p.add_argument("--design", default=None,
                   help="Optional design table listing every intended oligo, used "
                        "to zero-fill dropouts. Strongly recommended.")
    p.add_argument("--id-column", default="OligoID",
                   help="Column in --design holding the oligo identifier. The "
                        "identifier must match the alignment reference names.")
    p.add_argument("--subpool-column", default=None,
                   help="Column in --design naming each oligo's subpool. When "
                        "given, one row per subpool is reported in addition to "
                        "the pool-level row. Each sequencing sample normally "
                        "amplifies a single subpool, which is the unit the skew "
                        "ratio is meant to describe.")
    p.add_argument("--out", required=True, help="Output prefix.")
    p.add_argument("--unaligned-name", default="*",
                   help="Reference name used for unaligned reads.")
    p.add_argument("--low-count-threshold", type=int, default=10,
                   help="Oligos at or below this many reads are reported as "
                        "'low'.")
    return p.parse_args()


def skew_ratio(counts):
    """90th percentile / 10th percentile.

    An empty bottom decile (p10 == 0) gives inf, which is the honest answer
    for a pool with that much dropout.
    """
    if len(counts) == 0:
        return np.nan, np.nan, np.nan
    p10, p90 = np.percentile(counts, 10), np.percentile(counts, 90)
    ratio = (p90 / p10) if p10 > 0 else np.inf
    return ratio, p10, p90


def read_counts(path, unaligned_name):
    df = pd.read_csv(path, sep="\t", header=None, names=["count", "name"],
                     dtype={"count": np.int64, "name": str})
    unaligned = int(df.loc[df["name"] == unaligned_name, "count"].sum())
    df = df[df["name"] != unaligned_name].copy()
    return df, unaligned


def read_design(path, id_column, subpool_column=None):
    """Return a DataFrame with the id column and, optionally, the subpool column.

    Accepts either a headered table containing id_column, or a bare one-column
    list of identifiers (in which case a subpool column cannot be used).
    """
    df = pd.read_csv(path, sep="\t", dtype=str)
    if id_column in df.columns:
        out = df[[id_column]].copy()
        if subpool_column is not None:
            if subpool_column not in df.columns:
                sys.exit("ERROR: --design {} has no subpool column {!r}.\n"
                         "Columns: {}".format(path, subpool_column,
                                              ", ".join(df.columns)))
            out[subpool_column] = df[subpool_column]
    elif df.shape[1] == 1:
        if subpool_column is not None:
            sys.exit("ERROR: --subpool-column {!r} requested but --design {} is "
                     "a bare one-column list of IDs.".format(subpool_column, path))
        col = pd.read_csv(path, sep="\t", header=None, dtype=str).iloc[:, 0]
        out = pd.DataFrame({id_column: col})
    else:
        sys.exit("ERROR: --design {} has no column {!r}.\nColumns: {}".format(
            path, id_column, ", ".join(df.columns)))

    out = out.dropna(subset=[id_column])
    out[id_column] = out[id_column].astype(str)
    out = out.drop_duplicates(subset=[id_column])
    if out.empty:
        sys.exit("ERROR: no oligo IDs found in --design {}".format(path))
    return out.reset_index(drop=True)


def subset_stats(full, low_threshold):
    """Design-anchored statistics for one (sample, subpool) subset.

    `full` is the design subset left-joined onto the observed counts, so
    dropouts are present with count 0.
    """
    counts = full["count"].values
    detected = counts > 0
    r_all, p10_all, p90_all = skew_ratio(counts)
    r_det, p10_det, p90_det = skew_ratio(counts[detected])
    return {
        "n_designed": int(len(counts)),
        "n_detected": int(detected.sum()),
        "n_undetected": int((~detected).sum()),
        "pct_detected": round(100.0 * detected.sum() / len(counts), 2) if len(counts) else np.nan,
        "n_low_count": int((counts <= low_threshold).sum()),
        "p10": p10_all,
        "p50": float(np.percentile(counts, 50)) if len(counts) else np.nan,
        "p90": p90_all,
        "skew": r_all,
        "p10_detected": p10_det,
        "p90_detected": p90_det,
        "skew_detected": r_det,
    }


def main():
    args = parseargs()

    design = (read_design(args.design, args.id_column, args.subpool_column)
              if args.design else None)
    design_ids = design[args.id_column].tolist() if design is not None else None

    if args.subpool_column and design is None:
        sys.exit("ERROR: --subpool-column requires --design.")

    per_sample_counts = {}
    rows = []

    for path in args.counts:
        sample = os.path.basename(path)
        for suffix in (".count.txt", ".counts.txt", ".count_read1.txt", ".txt"):
            if sample.endswith(suffix):
                sample = sample[: -len(suffix)]
                break

        observed, unaligned = read_counts(path, args.unaligned_name)
        aligned = int(observed["count"].sum())

        row = {
            "sample": sample,
            "total_reads": aligned + unaligned,
            "aligned_reads": aligned,
            "unaligned_reads": unaligned,
            "pct_aligned": round(100.0 * aligned / (aligned + unaligned), 2)
            if (aligned + unaligned) else np.nan,
            "n_detected": int(len(observed)),
        }

        ## Skew over detected oligos only (what the counts file alone supports).
        r, p10, p90 = skew_ratio(observed["count"].values)
        row.update({"skew_detected": r, "p10_detected": p10, "p90_detected": p90})

        if design_ids is not None:
            full = (pd.DataFrame({args.id_column: design_ids})
                      .merge(observed.rename(columns={"name": args.id_column}),
                             on=args.id_column, how="left"))
            full["count"] = full["count"].fillna(0).astype(np.int64)

            off_target = int(len(observed)) - int((full["count"] > 0).sum())
            r_d, p10_d, p90_d = skew_ratio(full["count"].values)

            row.update({
                "n_designed": int(len(full)),
                "n_undetected": int((full["count"] == 0).sum()),
                "pct_detected": round(100.0 * (full["count"] > 0).sum() / len(full), 2),
                "n_low_count": int((full["count"] <= args.low_count_threshold).sum()),
                "reads_not_in_design": off_target,
                "skew": r_d, "p10": p10_d, "p50": float(np.percentile(full["count"], 50)),
                "p90": p90_d,
            })
            per_sample_counts[sample] = full.set_index(args.id_column)["count"]
        else:
            row.update({"skew": r, "p10": p10,
                        "p50": float(np.percentile(observed["count"], 50))
                        if len(observed) else np.nan,
                        "p90": p90})
            per_sample_counts[sample] = observed.set_index("name")["count"]

        if args.subpool_column:
            row["subpool"] = POOL_LEVEL
            row["subpool_reads"] = aligned
        rows.append(row)

        ## One row per subpool. Each sequencing sample normally amplifies a
        ## single subpool, so these -- not the pool-level row above -- are the
        ## numbers to read.
        if args.subpool_column:
            joined = full.merge(design, on=args.id_column, how="left")
            for name, grp in joined.groupby(args.subpool_column, sort=True):
                sub_reads = int(grp["count"].sum())
                srow = {
                    "sample": sample,
                    "subpool": name,
                    "subpool_reads": sub_reads,
                    "pct_of_aligned": round(100.0 * sub_reads / aligned, 2)
                    if aligned else np.nan,
                    "reads_not_in_design": np.nan,
                }
                srow.update(subset_stats(grp, args.low_count_threshold))
                rows.append(srow)

    summary = pd.DataFrame(rows)

    ## Stable, readable column order.
    lead = ["sample", "subpool", "total_reads", "aligned_reads", "unaligned_reads",
            "pct_aligned", "subpool_reads", "pct_of_aligned"]
    design_cols = ["n_designed", "n_detected", "n_undetected", "pct_detected",
                   "n_low_count", "reads_not_in_design"]
    stat_cols = ["p10", "p50", "p90", "skew", "p10_detected", "p90_detected",
                 "skew_detected"]
    order = [c for c in lead + design_cols + stat_cols if c in summary.columns]
    summary = summary[order]

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    summary.to_csv(args.out + ".skew.tsv", sep="\t", index=False, float_format="%.4f")

    matrix = pd.DataFrame(per_sample_counts).fillna(0).astype(np.int64)
    matrix.index.name = args.id_column if design_ids is not None else "name"
    matrix.to_csv(args.out + ".counts.tsv", sep="\t")

    ## Human-readable echo so the number is visible in the job log.
    with pd.option_context("display.width", 200, "display.max_columns", 50):
        print(summary.to_string(index=False))
    if design_ids is None:
        print("\nNOTE: no --design given, so skew is over DETECTED oligos only and\n"
              "      excludes dropouts. Pass --design for the pool-level number.",
              file=sys.stderr)


if __name__ == "__main__":
    main()
