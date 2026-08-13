#!/usr/bin/env python3
"""
Filter candidate EVEs by positional overlap with coding exons and TEs.

Context
-------
In this version of the detection pipeline the reverse-BLAST-vs-nr false-positive
removal step was deliberately skipped ("keep all genes"), so the combined_data
tables still contain likely artifacts: regions that are really host coding
sequence, or TE-encoded proteins (RT / integrase / GAG) that resemble viral
proteins. This script removes those before the within-/cross-species
summarisation is re-run, and writes a per-threshold report so the impact is
auditable.

Keep rule (per EVE row, at threshold T)
---------------------------------------
    characterized_exon_overlap = (exons_overlap_pct > exon_T)
                                 AND the overlapped exon belongs to a
                                     CHARACTERIZED gene
    te_overlap                 = (tes_overlap_pct  > te_T)

    KEEP = (NOT te_overlap) AND (NOT characterized_exon_overlap)

Design decisions (locked in with the user after a critical-thinking review):
  * Gene false-positives are judged on EXON (coding) overlap, not whole-gene
    overlap. `genes_overlap_pct` is 100 for every intronic EVE (the gene span
    includes its introns), so a whole-gene filter would discard all intronic
    EVEs, which are non-coding insertions and not plausible false positives.
    `exons_overlap_pct` is 0 for intronic and >0 for exonic, so it cleanly
    targets the real artifact mode and keeps true intronic EVEs.
  * An "uncharacterized" overlapped gene RESCUES the exon criterion only
    (uncharacterized LOC genes are frequently EVE/TE-derived ORFs miscalled as
    genes). A TE overlap above threshold still removes the EVE.
  * Thresholds are swept (default 10/30/50) so conclusions can be shown to be
    robust to the (otherwise arbitrary) cutoff.

A gene is "characterized" if its product description is a real, named product:
not empty, not "none", and not containing any of the --uncharacterized-terms
(default: "uncharacterized"). The exon product (`exons_product`) is used; it may
be ';'-separated when an EVE overlaps several exons -- the EVE is treated as
overlapping a characterized exon if ANY token is characterized (i.e. it is
rescued only when ALL overlapped products are uncharacterized/empty).

USAGE
-----
    python3 filter_EVEs.py -i Annotated_tables -o . --thresholds 10,30,50

Outputs, for each threshold T:
    filtered_t{T}/{Species_ID}/{Species_ID}.combined_data.tsv   (kept rows, all columns)
    filtered_t{T}/filter_report.tsv                             (per-species impact)
The per-species subfolder layout matches what SumEVEs_Inside_species_v3.py and
SumEVEs_CrossSpecies_v4.py expect, so the rest of the pipeline runs unchanged.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

EXON_PCT_COL = "exons_overlap_pct"
EXON_PROD_COL = "exons_product"
TE_PCT_COL = "tes_overlap_pct"
GENE_PROD_COL = "genes_product"        # fallback for the uncharacterized check
SPECIES_ID_COL = "species_id"
REQUIRED = {EXON_PCT_COL, EXON_PROD_COL, TE_PCT_COL, SPECIES_ID_COL}


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("-i", "--input-dir", required=True,
                   help="Folder of per-species *.combined_data.tsv (Annotated_tables/)")
    p.add_argument("-o", "--output-dir", required=True,
                   help="Base output dir; filtered_t{T}/ subfolders are created under it")
    p.add_argument("--thresholds", default="10,30,50",
                   help="Comma-separated overlap %% cutoffs to sweep (default 10,30,50)")
    p.add_argument("--exon-threshold", type=float, default=None,
                   help="Fix the exon cutoff instead of sweeping it (optional)")
    p.add_argument("--te-threshold", type=float, default=None,
                   help="Fix the TE cutoff instead of sweeping it (optional)")
    p.add_argument("--uncharacterized-terms", default="uncharacterized",
                   help="Comma-separated substrings that mark a product as NOT "
                        "well-characterized (case-insensitive). Empty / 'none' "
                        "products always count as not-characterized. "
                        "Default: 'uncharacterized'")
    return p.parse_args()


def has_characterized_token(product, unchar_terms):
    """True if a ';'-separated product string contains at least one real,
    characterized product name."""
    if product is None:
        return False
    s = str(product)
    for tok in s.split(";"):
        low = tok.strip().lower()
        if low in ("", "none", "nan"):
            continue                       # unnamed -> not characterized
        if any(term in low for term in unchar_terms):
            continue                       # uncharacterized / hypothetical / ...
        return True                        # a genuine named product
    return False


def filter_one(df, exon_t, te_t, unchar_terms):
    """Return (kept_df, stats_dict) for a single species at one threshold pair."""
    exon_pct = pd.to_numeric(df[EXON_PCT_COL], errors="coerce").fillna(0.0)
    te_pct = pd.to_numeric(df[TE_PCT_COL], errors="coerce").fillna(0.0)

    char_exon = df[EXON_PROD_COL].apply(
        lambda p: has_characterized_token(p, unchar_terms))

    exon_over_thr = exon_pct > exon_t
    characterized_exon_overlap = exon_over_thr & char_exon
    te_overlap = te_pct > te_t

    keep = (~te_overlap) & (~characterized_exon_overlap)

    stats = {
        "N_in": int(len(df)),
        "N_kept": int(keep.sum()),
        "N_removed_TE": int(te_overlap.sum()),
        "N_removed_exon_characterized_only": int(
            (characterized_exon_overlap & ~te_overlap).sum()),
        "N_rescued_uncharacterized_exon": int(
            (exon_over_thr & ~char_exon).sum()),
    }
    stats["Pct_kept"] = round(100.0 * stats["N_kept"] / stats["N_in"], 2) \
        if stats["N_in"] else 0.0
    return df.loc[keep].copy(), stats


def main():
    args = parse_args()
    in_dir = Path(args.input_dir)
    out_base = Path(args.output_dir)
    files = sorted(in_dir.glob("*.combined_data.tsv"))
    if not files:
        sys.exit(f"ERROR: no *.combined_data.tsv under {in_dir}")

    thresholds = [float(t) for t in args.thresholds.split(",") if t.strip()]
    unchar_terms = [t.strip().lower() for t in
                    args.uncharacterized_terms.split(",") if t.strip()]

    # Load every species once.
    species = {}
    for f in files:
        df = pd.read_csv(f, sep="\t", low_memory=False)
        missing = REQUIRED - set(df.columns)
        if missing:
            sys.exit(f"ERROR: {f.name} is missing columns: {sorted(missing)}")
        sid = str(df[SPECIES_ID_COL].iloc[0]) if len(df) else f.stem.replace(
            ".combined_data", "")
        species[sid] = df
        print(f"Loaded {f.name}: {len(df):,} rows  (Species_ID={sid})")

    for t in thresholds:
        exon_t = args.exon_threshold if args.exon_threshold is not None else t
        te_t = args.te_threshold if args.te_threshold is not None else t
        tdir = out_base / f"filtered_t{int(t) if t == int(t) else t}"
        tdir.mkdir(parents=True, exist_ok=True)
        print(f"\n=== Threshold {t}%  (exon>{exon_t}, TE>{te_t}) ===")

        report = []
        for sid, df in species.items():
            kept, stats = filter_one(df, exon_t, te_t, unchar_terms)
            sp_dir = tdir / sid
            sp_dir.mkdir(parents=True, exist_ok=True)
            out_f = sp_dir / f"{sid}.combined_data.tsv"
            kept.to_csv(out_f, sep="\t", index=False)
            if stats["N_kept"] == 0:
                print(f"  WARNING: {sid} has 0 EVEs after filtering")
            stats = {"Species_ID": sid, "exon_threshold": exon_t,
                     "te_threshold": te_t, **stats}
            report.append(stats)
            print(f"  {sid:<28} {stats['N_in']:>7,} -> {stats['N_kept']:>6,} "
                  f"kept ({stats['Pct_kept']:>5}% )  "
                  f"[TE-rm {stats['N_removed_TE']:,}, "
                  f"exon-rm {stats['N_removed_exon_characterized_only']:,}, "
                  f"rescued {stats['N_rescued_uncharacterized_exon']:,}]")

        rep = pd.DataFrame(report)
        totals = {
            "Species_ID": "TOTAL", "exon_threshold": exon_t, "te_threshold": te_t,
            "N_in": int(rep["N_in"].sum()), "N_kept": int(rep["N_kept"].sum()),
            "N_removed_TE": int(rep["N_removed_TE"].sum()),
            "N_removed_exon_characterized_only":
                int(rep["N_removed_exon_characterized_only"].sum()),
            "N_rescued_uncharacterized_exon":
                int(rep["N_rescued_uncharacterized_exon"].sum()),
        }
        totals["Pct_kept"] = round(100.0 * totals["N_kept"] / totals["N_in"], 2)
        rep = pd.concat([rep, pd.DataFrame([totals])], ignore_index=True)
        rep_f = tdir / "filter_report.tsv"
        rep.to_csv(rep_f, sep="\t", index=False)
        print(f"  wrote {rep_f}  (overall kept {totals['Pct_kept']}% )")

    print("\nDone. Next: run SumEVEs_Inside_species_v3.py on each "
          "filtered_t*/{Species}/ then SumEVEs_CrossSpecies_v4.py.")


if __name__ == "__main__":
    main()
