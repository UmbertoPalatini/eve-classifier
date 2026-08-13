#!/usr/bin/env python3
"""
Within-species EVE summary tables (v3).

Reads a per-species combined_data.tsv (output of the EVE-classifier +
intersect pipeline) and produces two summary tables:

  1. {species}.summary_table_v3.tsv
     One row per virus_group. Same structure as the existing v2 summary
     but with TWO ADDITIONAL COLUMNS:
        - Total_Integration_Length_bp
        - Avg_per_EVE_bp_check  (== Total / Total_EVEs, for QC)

  2. {species}.family_summary.tsv
     One row per (virus_group, viral Family). Counts and total
     integration length per viral family.

EVE = unique qseqid (one merged genomic region). When the same qseqid
has multiple BLAST hits to different proteins/families, the Family
assignment for the family-level table is taken from the BEST HIT
(highest bitscore, ties broken by lowest evalue).

USAGE:
    python3 SumEVEs_Inside_species_v3.py \\
        -i path/to/Aedes_aegypti.combined_data.tsv \\
        -o output_dir
"""

import argparse
import sys
from pathlib import Path
import pandas as pd
import numpy as np


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", "--input", required=True,
                   help="Path to {species}.combined_data.tsv")
    p.add_argument("-o", "--output-dir", required=True,
                   help="Output directory (created if missing)")
    p.add_argument("-s", "--species-id",
                   help="Override Species_ID for output (default: read from file)")
    p.add_argument("--prefix",
                   help="Output filename prefix (default: derived from input filename)")
    return p.parse_args()


def best_hit_per_eve(df):
    """Pick one row per qseqid: highest bitscore, then lowest evalue."""
    df = df.sort_values(["qseqid", "bitscore", "evalue"],
                        ascending=[True, False, True])
    return df.drop_duplicates(subset="qseqid", keep="first").copy()


def build_group_summary(df_unique, df_all):
    """One row per virus_group.

    df_unique : one row per EVE (best hit)
    df_all    : full hits (used for diversity counts that should consider
                all annotated proteins, matching v2 behavior — but the v2
                script counted from the unique-EVE frame too, so we mirror
                that).
    """
    rows = []
    for vg, g in df_unique.groupby("virus_group", sort=True):
        total_eves = len(g)
        total_bp = int(g["integration_length"].sum())

        loc = g["location_type"].value_counts()
        n_exo = int(loc.get("exonic", 0))
        n_int = int(loc.get("intronic", 0))
        n_ig  = int(loc.get("intergenic", 0))

        eves_gene = int((g["genes_overlap_pct"] > 0).sum())
        eves_exon = int((g["exons_overlap_pct"] > 0).sum())
        eves_te   = int((g["tes_overlap_pct"]   > 0).sum())

        # Avg overlap pct conditioned on overlap > 0 (matches v2 semantics:
        # 0.0 if no overlap; otherwise mean over rows with overlap)
        def cond_mean(s):
            sub = s[s > 0]
            return round(float(sub.mean()), 2) if len(sub) else 0.0

        # Top family / genus (by EVE count). Exclude "Unclassified" (no
        # family assigned by the pipeline) and "none" so they don't get
        # counted as a real family/genus in the diversity metrics.
        fam = g["Family"].replace({"none": np.nan,
                                   "Unclassified": np.nan}).dropna()
        gen = g["Genus"].replace("none", np.nan).dropna()
        top_fam = fam.value_counts().head(1)
        top_gen = gen.value_counts().head(1)

        rows.append({
            "Species_ID": g["species_id"].iloc[0],
            "Virus_Group": vg,
            "Total_EVEs": total_eves,
            "Total_Integration_Length_bp": total_bp,
            "Unique_Viral_Families": int(fam.nunique()),
            "Unique_Viral_Genera":   int(gen.nunique()),
            "Unique_Viral_Species":  int(g["Species"].replace("none", np.nan).dropna().nunique()),
            "Avg_Integration_Length_bp":    round(float(g["integration_length"].mean()), 2),
            "Median_Integration_Length_bp": round(float(g["integration_length"].median()), 2),
            "Min_Integration_Length_bp":    int(g["integration_length"].min()),
            "Max_Integration_Length_bp":    int(g["integration_length"].max()),
            "StdDev_Integration_Length_bp": round(float(g["integration_length"].std(ddof=1)), 2)
                                             if total_eves > 1 else 0.0,
            "Count_Exonic":    n_exo,
            "Count_Intronic":  n_int,
            "Count_Intergenic": n_ig,
            "Pct_Exonic":      round(100 * n_exo / total_eves, 2),
            "Pct_Intronic":    round(100 * n_int / total_eves, 2),
            "Pct_Intergenic":  round(100 * n_ig  / total_eves, 2),
            "EVEs_Overlapping_Genes":  eves_gene,
            "Pct_Overlapping_Genes":   round(100 * eves_gene / total_eves, 2),
            "Avg_Gene_Overlap_Pct":    cond_mean(g["genes_overlap_pct"]),
            "EVEs_Overlapping_Exons":  eves_exon,
            "Pct_Overlapping_Exons":   round(100 * eves_exon / total_eves, 2),
            "Avg_Exon_Overlap_Pct":    cond_mean(g["exons_overlap_pct"]),
            "EVEs_With_TE_Overlap":    eves_te,
            "Pct_With_TE_Overlap":     round(100 * eves_te / total_eves, 2),
            "Avg_TE_Overlap_Pct":      cond_mean(g["tes_overlap_pct"]),
            "Top_Viral_Family":  top_fam.index[0] if len(top_fam) else "none",
            "Top_Family_Count":  int(top_fam.iloc[0]) if len(top_fam) else 0,
            "Top_Viral_Genus":   top_gen.index[0] if len(top_gen) else "none",
            "Top_Genus_Count":   int(top_gen.iloc[0]) if len(top_gen) else 0,
        })
    return pd.DataFrame(rows)


def build_family_summary(df_unique):
    """One row per (virus_group, Family).

    Uses the unique-EVE frame (best hit per qseqid) so a single EVE is
    counted in exactly one family. EVEs with Family == 'none' are kept
    as their own row so totals reconcile with the group-level table.
    """
    g = df_unique.groupby(["virus_group", "Family"], dropna=False, sort=True)
    out = g.agg(
        Species_ID=("species_id", "first"),
        N_EVEs=("qseqid", "nunique"),
        Total_Integration_Length_bp=("integration_length", "sum"),
        Avg_Integration_Length_bp=("integration_length", "mean"),
        Median_Integration_Length_bp=("integration_length", "median"),
        Min_Integration_Length_bp=("integration_length", "min"),
        Max_Integration_Length_bp=("integration_length", "max"),
        Unique_Genera=("Genus",   lambda s: s.replace("none", np.nan).dropna().nunique()),
        Unique_Species=("Species", lambda s: s.replace("none", np.nan).dropna().nunique()),
        Count_Exonic=("location_type",   lambda s: int((s == "exonic").sum())),
        Count_Intronic=("location_type", lambda s: int((s == "intronic").sum())),
        Count_Intergenic=("location_type", lambda s: int((s == "intergenic").sum())),
        EVEs_With_TE_Overlap=("tes_overlap_pct", lambda s: int((s > 0).sum())),
    ).reset_index().rename(columns={"virus_group": "Virus_Group"})

    # Add % within virus group + round
    totals = out.groupby("Virus_Group")["N_EVEs"].transform("sum")
    out["Pct_of_Virus_Group_EVEs"] = (100 * out["N_EVEs"] / totals).round(2)

    bp_totals = out.groupby("Virus_Group")["Total_Integration_Length_bp"].transform("sum")
    out["Pct_of_Virus_Group_bp"] = (100 * out["Total_Integration_Length_bp"] / bp_totals).round(2)

    for c in ["Avg_Integration_Length_bp", "Median_Integration_Length_bp"]:
        out[c] = out[c].round(2)
    out["Total_Integration_Length_bp"] = out["Total_Integration_Length_bp"].astype(int)

    # Sort: virus group asc, then N_EVEs desc within group
    out = out.sort_values(["Virus_Group", "N_EVEs"], ascending=[True, False])

    # Reorder columns
    cols = ["Species_ID", "Virus_Group", "Family",
            "N_EVEs", "Pct_of_Virus_Group_EVEs",
            "Total_Integration_Length_bp", "Pct_of_Virus_Group_bp",
            "Avg_Integration_Length_bp", "Median_Integration_Length_bp",
            "Min_Integration_Length_bp", "Max_Integration_Length_bp",
            "Unique_Genera", "Unique_Species",
            "Count_Exonic", "Count_Intronic", "Count_Intergenic",
            "EVEs_With_TE_Overlap"]
    return out[cols]


def main():
    args = parse_args()
    in_path = Path(args.input)
    if not in_path.exists():
        sys.exit(f"ERROR: input not found: {in_path}")

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    prefix = args.prefix or in_path.stem.replace(".combined_data", "")

    print(f"Loading {in_path} ...")
    df = pd.read_csv(in_path, sep="\t", low_memory=False)
    print(f"  {len(df):,} rows, {df['qseqid'].nunique():,} unique EVEs")

    # Normalise missing taxonomy. The pipeline emits two missingness flavors:
    #   - the literal string "none"  (genes/exons/tes columns, no overlap)
    #   - empty / whitespace strings (taxonomy lookup failed at run time)
    # For the family column we want every EVE accounted for, so we collapse
    # both to the explicit label "Unclassified". Genus / Species are left
    # using "none"/NaN so they don't inflate diversity counts.
    # fillna("") BEFORE astype(str): pandas < 3 turned missing values into the
    # literal string "nan" (caught below), but pandas 3.0 makes astype(str)
    # preserve them as NA, so the comparisons below all evaluate to NA and the
    # relabelling silently does nothing — missing families then reach the
    # supplementary table as blank cells instead of "Unclassified".
    # (Verified label-only: counts and Unique_Viral_Families were unaffected.)
    fam = df["Family"].fillna("").astype(str).str.strip()
    n_missing = int(((fam == "") | (fam.str.lower() == "none") |
                     (fam.str.lower() == "nan")).sum())
    df["Family"] = fam.where(~((fam == "") |
                               (fam.str.lower() == "none") |
                               (fam.str.lower() == "nan")),
                             "Unclassified")
    if n_missing:
        print(f"  {n_missing:,} rows had no Family assignment "
              f"-> labelled 'Unclassified'")

    # Override Species_ID if requested
    if args.species_id:
        df["species_id"] = args.species_id

    # One row per EVE (best hit)
    df_unique = best_hit_per_eve(df)
    print(f"  {len(df_unique):,} unique EVEs after best-hit deduplication")

    # --- Table 1: group-level summary (v3, with total bp) ---
    group = build_group_summary(df_unique, df)
    out_group = out_dir / f"{prefix}.summary_table_v3.tsv"
    group.to_csv(out_group, sep="\t", index=False)
    print(f"  wrote {out_group}  ({len(group)} virus groups)")

    # --- Table 2: family-level summary ---
    fam = build_family_summary(df_unique)
    out_fam = out_dir / f"{prefix}.family_summary.tsv"
    fam.to_csv(out_fam, sep="\t", index=False)
    print(f"  wrote {out_fam}  ({len(fam)} virus_group x family rows)")

    # Quick QC: total bp and total EVE counts must reconcile across the two tables
    g_bp = group.set_index("Virus_Group")["Total_Integration_Length_bp"]
    f_bp = fam.groupby("Virus_Group")["Total_Integration_Length_bp"].sum()
    g_n  = group.set_index("Virus_Group")["Total_EVEs"]
    f_n  = fam.groupby("Virus_Group")["N_EVEs"].sum()
    if not (g_bp.equals(f_bp) and g_n.equals(f_n)):
        print("WARNING: totals do not reconcile between the two tables")
        print(pd.DataFrame({"group_bp": g_bp, "fam_bp": f_bp,
                            "group_n": g_n, "fam_n": f_n}))
    else:
        print("  QC: group-level totals reconcile with family-level sums ✓")


if __name__ == "__main__":
    main()
