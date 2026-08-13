#!/usr/bin/env python3
"""
Cross-species EVE comparison (v4).

INPUT: per-species v3 outputs from SumEVEs_Inside_species_v3.py
       (*.summary_table_v3.tsv and *.family_summary.tsv)
       plus a genome sizes TSV (Species_ID, Genome_Size_Gb).

OUTPUT: tables/ and plots/ subfolders, plus tidy_for_R/ which holds the
        long-format tables the companion R script (SumEVEs_CrossSpecies_stats_v1.R)
        consumes for inferential statistics.

Compared to v3 this script:
  - reads the v3 per-species tables (with Total_Integration_Length_bp)
  - emits a tidy long table for the R stats script
  - replaces pies with 100%-stacked composition bars and family heatmaps
  - replaces grouped-bars-of-EVEs-per-Mbp with lollipops on a log axis
  - produces presence/absence + Jaccard distance figures for Q2
  - does NO inferential stats (delegated to the R script)
"""

import argparse
import sys
from pathlib import Path
from datetime import datetime

import numpy as np
import pandas as pd

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import seaborn as sns
    PLOTTING = True
except ImportError:
    PLOTTING = False


# ----------------------------------------------------------------------
# I/O
# ----------------------------------------------------------------------
def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("-i", "--input-dir", required=True,
                   help="Directory holding per-species subfolders with "
                        "*.summary_table_v3.tsv and *.family_summary.tsv")
    p.add_argument("-g", "--genome-sizes", required=True,
                   help="TSV with columns Species_ID, Genome_Size_Gb")
    p.add_argument("-o", "--output-dir", required=True,
                   help="Output directory (created)")
    p.add_argument("--no-plots", action="store_true")
    return p.parse_args()


def make_dirs(base):
    base = Path(base)
    sub = {k: base / k for k in
           ("tables", "tidy_for_R", "plots",
            "plots/abundance", "plots/composition",
            "plots/location_te", "plots/diversity")}
    for d in sub.values():
        d.mkdir(parents=True, exist_ok=True)
    return {**{"base": base}, **sub}


def load_inputs(input_dir):
    """Collect *summary_table_v3.tsv and *family_summary.tsv from per-species subdirs."""
    input_dir = Path(input_dir)
    grp_files = sorted(input_dir.glob("*/*.summary_table_v3.tsv"))
    fam_files = sorted(input_dir.glob("*/*.family_summary.tsv"))
    if not grp_files:
        sys.exit(f"ERROR: no *.summary_table_v3.tsv under {input_dir}")

    grp = pd.concat([pd.read_csv(f, sep="\t") for f in grp_files], ignore_index=True)
    fam = pd.concat([pd.read_csv(f, sep="\t") for f in fam_files], ignore_index=True)
    print(f"Loaded {len(grp_files)} species, {len(grp)} group-level rows, "
          f"{len(fam)} family-level rows")
    return grp, fam


def load_genome_sizes(path):
    g = pd.read_csv(path, sep="\t")
    if not {"Species_ID", "Genome_Size_Gb"}.issubset(g.columns):
        sys.exit("Genome sizes TSV must have columns Species_ID, Genome_Size_Gb")
    g["Genome_Size_Mbp"] = g["Genome_Size_Gb"] * 1000.0
    return g


# ----------------------------------------------------------------------
# Tables
# ----------------------------------------------------------------------
def per_species_totals(grp, gsz):
    """One row per species: total EVEs, total bp, density, occupancy,
    plus genomic-location and TE-overlap counts/percentages aggregated
    across viral groups.

    Percentages are recomputed from the summed counts (NOT averaged
    across virus groups) because group sizes differ by 3+ orders of
    magnitude — averaging the per-group percentages would weight a
    Monodnaviria group of 2 EVEs the same as a Varidnaviria group of
    >10,000 EVEs.
    """
    s = (grp.groupby("Species_ID")
            .agg(Total_EVEs=("Total_EVEs", "sum"),
                 Total_Integration_Length_bp=("Total_Integration_Length_bp", "sum"),
                 N_Virus_Groups=("Virus_Group", "nunique"),
                 N_Viral_Families_Reported=("Unique_Viral_Families", "sum"),
                 Count_Exonic=("Count_Exonic", "sum"),
                 Count_Intronic=("Count_Intronic", "sum"),
                 Count_Intergenic=("Count_Intergenic", "sum"),
                 EVEs_Overlapping_Genes=("EVEs_Overlapping_Genes", "sum"),
                 EVEs_Overlapping_Exons=("EVEs_Overlapping_Exons", "sum"),
                 EVEs_With_TE_Overlap=("EVEs_With_TE_Overlap", "sum"))
            .reset_index()
            .merge(gsz, on="Species_ID", how="left"))

    s["EVEs_per_Mbp"] = (s["Total_EVEs"] / s["Genome_Size_Mbp"]).round(3)
    s["Pct_Genome_Occupancy"] = (
        100.0 * s["Total_Integration_Length_bp"] / (s["Genome_Size_Mbp"] * 1e6)
    ).round(4)

    s["Pct_Exonic"]    = (100.0 * s["Count_Exonic"]    / s["Total_EVEs"]).round(2)
    s["Pct_Intronic"]  = (100.0 * s["Count_Intronic"]  / s["Total_EVEs"]).round(2)
    s["Pct_Intergenic"] = (100.0 * s["Count_Intergenic"] / s["Total_EVEs"]).round(2)
    s["Pct_Overlapping_Genes"] = (
        100.0 * s["EVEs_Overlapping_Genes"] / s["Total_EVEs"]).round(2)
    s["Pct_Overlapping_Exons"] = (
        100.0 * s["EVEs_Overlapping_Exons"] / s["Total_EVEs"]).round(2)
    s["Pct_With_TE_Overlap"] = (
        100.0 * s["EVEs_With_TE_Overlap"] / s["Total_EVEs"]).round(2)

    # Tidy column order
    cols = ["Species_ID",
            "Genome_Size_Gb", "Genome_Size_Mbp",
            "Total_EVEs", "Total_Integration_Length_bp",
            "EVEs_per_Mbp", "Pct_Genome_Occupancy",
            "N_Virus_Groups", "N_Viral_Families_Reported",
            "Count_Exonic", "Count_Intronic", "Count_Intergenic",
            "Pct_Exonic", "Pct_Intronic", "Pct_Intergenic",
            "EVEs_Overlapping_Genes", "Pct_Overlapping_Genes",
            "EVEs_Overlapping_Exons", "Pct_Overlapping_Exons",
            "EVEs_With_TE_Overlap", "Pct_With_TE_Overlap"]
    s = s[cols]

    return s.sort_values("EVEs_per_Mbp", ascending=False)


def tidy_long(grp, gsz):
    """Long-format (Species, Virus_Group, count, bp, genome) for the R stats script."""
    out = (grp[["Species_ID", "Virus_Group", "Total_EVEs",
                "Total_Integration_Length_bp"]]
           .merge(gsz[["Species_ID", "Genome_Size_Mbp"]], on="Species_ID"))
    out = out.rename(columns={"Total_EVEs": "N_EVEs",
                              "Total_Integration_Length_bp": "EVE_bp"})
    out["EVEs_per_Mbp"] = out["N_EVEs"] / out["Genome_Size_Mbp"]
    out["Pct_Genome"] = 100.0 * out["EVE_bp"] / (out["Genome_Size_Mbp"] * 1e6)
    return out


def family_wide(fam):
    """Wide matrix: rows = species, cols = (virus_group / family), values = N_EVEs.
    Two flavors: one keyed by Family alone, one by Virus_Group | Family."""
    fam = fam.copy()
    fam["VG_Family"] = fam["Virus_Group"] + " | " + fam["Family"].astype(str)
    mat_fam = (fam.pivot_table(index="Species_ID", columns="Family",
                               values="N_EVEs", aggfunc="sum", fill_value=0)
                  .astype(int))
    mat_vgf = (fam.pivot_table(index="Species_ID", columns="VG_Family",
                               values="N_EVEs", aggfunc="sum", fill_value=0)
                  .astype(int))
    return mat_fam, mat_vgf


def shared_families(fam):
    """Per family: in how many species present, list of species."""
    pres = (fam.assign(present=lambda d: (d["N_EVEs"] > 0).astype(int))
                .groupby(["Virus_Group", "Family"])
                .agg(N_Species_Present=("Species_ID",
                                        lambda s: s[fam.loc[s.index, "N_EVEs"] > 0].nunique()),
                     Species_List=("Species_ID",
                                   lambda s: ",".join(sorted(
                                       set(fam.loc[s.index, "Species_ID"][fam.loc[s.index, "N_EVEs"] > 0])))),
                     Total_EVEs=("N_EVEs", "sum"),
                     Total_bp=("Total_Integration_Length_bp", "sum"))
                .reset_index()
                .sort_values(["N_Species_Present", "Total_EVEs"], ascending=[False, False]))
    return pres


# ----------------------------------------------------------------------
# Plots
# ----------------------------------------------------------------------
def order_species(per_species):
    return list(per_species.sort_values("EVEs_per_Mbp", ascending=False)["Species_ID"])


VG_ORDER = ["Varidnaviria", "Pararnavirae", "Duplodnaviria",
            "Riboviria nonRT", "Adnaviria", "Monodnaviria"]
VG_COLORS = {
    "Varidnaviria":    "#0072B2",
    "Pararnavirae":    "#D55E00",
    "Duplodnaviria":   "#009E73",
    "Riboviria nonRT": "#CC79A7",
    "Adnaviria":       "#F0E442",
    "Monodnaviria":    "#56B4E9",
}


def plot_abundance_lollipops(per_species, dirs):
    """Q1: two-panel lollipop — EVEs/Mbp and % genome occupancy."""
    sp = per_species.sort_values("EVEs_per_Mbp")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    for ax, col, title, xlab in zip(
        axes,
        ["EVEs_per_Mbp", "Pct_Genome_Occupancy"],
        ["A. EVE count density", "B. EVE sequence occupancy"],
        ["EVEs per Mbp", "% of genome covered by EVE sequence"],
    ):
        ax.hlines(sp["Species_ID"], 0, sp[col], color="grey", linewidth=1.5)
        ax.plot(sp[col], sp["Species_ID"], "o", markersize=8,
                color="#2c3e50")
        ax.set_xlabel(xlab); ax.set_title(title, loc="left", fontweight="bold")
        ax.grid(axis="x", linestyle=":", alpha=0.6)
        ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(dirs["plots/abundance"] / "abundance_lollipops.pdf")
    fig.savefig(dirs["plots/abundance"] / "abundance_lollipops.png", dpi=300)
    plt.close(fig)


def plot_grouped_density_log(tidy, dirs):
    """Per virus group, EVEs/Mbp on a log axis, grouped bars by species."""
    d = tidy.copy()
    d["EVEs_per_Mbp"] = d["EVEs_per_Mbp"].replace(0, np.nan)
    d["Virus_Group"] = pd.Categorical(d["Virus_Group"], categories=VG_ORDER, ordered=True)
    species_order = (d.groupby("Species_ID")["N_EVEs"].sum()
                       .sort_values(ascending=False).index.tolist())
    d["Species_ID"] = pd.Categorical(d["Species_ID"], categories=species_order, ordered=True)

    fig, ax = plt.subplots(figsize=(11, 5))
    sns.barplot(data=d, x="Species_ID", y="EVEs_per_Mbp", hue="Virus_Group",
                palette=VG_COLORS, ax=ax, edgecolor="grey", linewidth=0.3)
    ax.set_yscale("log")
    ax.set_ylabel("EVEs per Mbp (log scale)")
    ax.set_xlabel("")
    ax.set_title("EVE density per viral group, normalized by genome size",
                 fontweight="bold", loc="left")
    ax.tick_params(axis="x", rotation=35)
    for lbl in ax.get_xticklabels():
        lbl.set_horizontalalignment("right")
    ax.legend(title="Virus group", bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
    fig.tight_layout()
    fig.savefig(dirs["plots/abundance"] / "density_per_group_log.pdf")
    fig.savefig(dirs["plots/abundance"] / "density_per_group_log.png", dpi=300)
    plt.close(fig)


def plot_composition_100pct(grp, dirs, species_order):
    """Q2 (groups): 100%-stacked bar — composition of EVEs by virus group, per species."""
    mat = (grp.pivot_table(index="Species_ID", columns="Virus_Group",
                           values="Total_EVEs", fill_value=0)
              .reindex(species_order))
    pct = mat.divide(mat.sum(axis=1), axis=0) * 100.0
    pct = pct[[c for c in VG_ORDER if c in pct.columns]]

    fig, ax = plt.subplots(figsize=(10, 5))
    pct.plot(kind="bar", stacked=True, ax=ax,
             color=[VG_COLORS[c] for c in pct.columns],
             edgecolor="white", linewidth=0.4, width=0.85)
    ax.set_ylabel("% of EVEs"); ax.set_xlabel("")
    ax.set_title("Composition of EVEs by viral group", fontweight="bold", loc="left")
    ax.tick_params(axis="x", rotation=35)
    for lbl in ax.get_xticklabels():
        lbl.set_horizontalalignment("right")
    ax.legend(title="Virus group", bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
    ax.set_ylim(0, 100)
    fig.tight_layout()
    fig.savefig(dirs["plots/composition"] / "composition_by_virus_group.pdf")
    fig.savefig(dirs["plots/composition"] / "composition_by_virus_group.png", dpi=300)
    plt.close(fig)


def plot_family_heatmap(mat_fam, dirs, top_n=30):
    """Q2 (families): heatmap species × top-N families, log color scale."""
    totals = mat_fam.sum(axis=0).sort_values(ascending=False)
    top = totals.head(top_n).index
    sub = mat_fam[top]
    log_sub = np.log10(sub.replace(0, np.nan))

    fig, ax = plt.subplots(figsize=(max(8, 0.35 * len(top)), 5))
    sns.heatmap(log_sub, cmap="viridis", ax=ax,
                cbar_kws={"label": "log10(EVE count)"},
                linewidths=0.3, linecolor="white",
                annot=sub, fmt="d", annot_kws={"size": 7})
    ax.set_title(f"Top {len(top)} viral families across species (raw counts annotated)",
                 fontweight="bold", loc="left")
    ax.set_xlabel(""); ax.set_ylabel("")
    fig.tight_layout()
    fig.savefig(dirs["plots/composition"] / "family_heatmap_top.pdf")
    fig.savefig(dirs["plots/composition"] / "family_heatmap_top.png", dpi=300)
    plt.close(fig)


def plot_presence_absence(mat_fam, dirs):
    """Q2: binary presence/absence heatmap — shows core vs species-specific."""
    pa = (mat_fam > 0).astype(int)
    # order families by prevalence then total count
    prev = pa.sum(axis=0).sort_values(ascending=False)
    pa = pa[prev.index]
    fig, ax = plt.subplots(figsize=(max(10, 0.25 * pa.shape[1]), 4.5))
    sns.heatmap(pa, cmap=["#f5f5f5", "#2c3e50"], cbar=False, ax=ax,
                linewidths=0.3, linecolor="white")
    ax.set_xticklabels(ax.get_xticklabels(), rotation=70, ha="right", fontsize=7)
    ax.set_xlabel(""); ax.set_ylabel("")
    ax.set_title("Presence/absence of viral families across species "
                 "(dark = present)", fontweight="bold", loc="left")
    fig.tight_layout()
    fig.savefig(dirs["plots/composition"] / "family_presence_absence.pdf")
    fig.savefig(dirs["plots/composition"] / "family_presence_absence.png", dpi=300)
    plt.close(fig)


def plot_family_abundance(mat_fam, fam, gsz, dirs):
    """Heatmap of family abundance (EVEs per Mbp, log10) across species,
    with families grouped by their parent viral group.

    Layout: same orientation as plot_presence_absence (species rows,
    family columns), but family columns are sorted by virus_group
    (in VG_ORDER) and then by prevalence within each group. A thin
    coloured ribbon is drawn above the heatmap to mark the group blocks
    and a label is centred over each block.

    Absent families (0 EVEs in a species) are masked and rendered light
    grey so the figure remains comparable to the presence/absence plot.
    """
    # Normalise each species row by its genome size in Mbp.
    gmbp = (gsz.set_index("Species_ID")["Genome_Size_Mbp"]
              .reindex(mat_fam.index))
    if gmbp.isna().any():
        missing = gmbp.index[gmbp.isna()].tolist()
        print(f"WARNING: genome size missing for {missing}; rows dropped from "
              "abundance heatmap")
        mat_fam = mat_fam.loc[gmbp.dropna().index]
        gmbp = gmbp.dropna()

    dens = mat_fam.div(gmbp, axis=0)

    # Family -> virus_group lookup. A family should belong to exactly
    # one group given the best-hit rule, but defensively pick the group
    # that holds the most EVEs of that family across species.
    fam_to_vg = (fam.groupby(["Family", "Virus_Group"])["N_EVEs"]
                    .sum()
                    .reset_index()
                    .sort_values("N_EVEs", ascending=False)
                    .drop_duplicates("Family")
                    .set_index("Family")["Virus_Group"])

    # Order: virus_group (per VG_ORDER), then prevalence desc, then total density desc
    prev  = (dens > 0).sum(axis=0)
    total = dens.sum(axis=0)
    fam_meta = pd.DataFrame({
        "Family":      dens.columns,
        "Virus_Group": [fam_to_vg.get(f, "Unknown") for f in dens.columns],
        "prev":        prev.values,
        "total":       total.values,
    })
    vg_rank = {vg: i for i, vg in enumerate(VG_ORDER)}
    fam_meta["vg_rank"] = fam_meta["Virus_Group"].map(
        lambda v: vg_rank.get(v, len(VG_ORDER)))
    fam_meta = fam_meta.sort_values(
        ["vg_rank", "prev", "total"], ascending=[True, False, False])
    order = fam_meta["Family"].tolist()
    dens = dens[order]
    log_dens = np.log10(dens.replace(0, np.nan))

    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("#f5f5f5")

    # Figure: small ribbon axis on top, main heatmap below.
    n_fam = dens.shape[1]
    fig = plt.figure(figsize=(max(10, 0.25 * n_fam),
                              4.5 + 0.45))  # +0.45 inch for ribbon
    gs = fig.add_gridspec(
        nrows=2, ncols=2,
        width_ratios=[1, 0.02],         # heatmap + colorbar
        height_ratios=[0.12, 1],        # ribbon + heatmap
        hspace=0.04, wspace=0.02,
    )
    ax_ribbon = fig.add_subplot(gs[0, 0])
    ax        = fig.add_subplot(gs[1, 0])
    ax_cbar   = fig.add_subplot(gs[1, 1])

    sns.heatmap(log_dens, cmap=cmap, ax=ax, cbar_ax=ax_cbar,
                linewidths=0.3, linecolor="white",
                cbar_kws={"label": "EVEs per Mbp (log$_{10}$)"})
    ax.set_xticklabels(ax.get_xticklabels(), rotation=70, ha="right", fontsize=7)
    ax.set_xlabel(""); ax.set_ylabel("")

    # Draw the virus-group ribbon: one rectangle per contiguous block,
    # label centred above each block.
    ax_ribbon.set_xlim(0, n_fam)
    ax_ribbon.set_ylim(0, 1)
    ax_ribbon.set_xticks([]); ax_ribbon.set_yticks([])
    for spine in ax_ribbon.spines.values():
        spine.set_visible(False)

    vg_seq = fam_meta["Virus_Group"].tolist()
    i = 0
    while i < n_fam:
        j = i
        while j < n_fam and vg_seq[j] == vg_seq[i]:
            j += 1
        vg = vg_seq[i]
        colour = VG_COLORS.get(vg, "#999999")
        ax_ribbon.add_patch(plt.Rectangle(
            (i, 0), j - i, 1, facecolor=colour,
            edgecolor="white", linewidth=0.8))
        # Label: small group blocks (e.g. Monodnaviria = 1 family) get
        # a tiny abbreviation to avoid overflow.
        label = vg if (j - i) >= 3 else vg.split()[0][:4]
        ax_ribbon.text((i + j) / 2, 0.5, label,
                       ha="center", va="center", fontsize=8,
                       color="white", fontweight="bold")
        i = j

    fig.suptitle(
        "Viral family abundance across species "
        "(EVEs per Mbp, log scale; grey = absent)",
        fontweight="bold", x=0.01, ha="left", y=0.995)

    fig.savefig(dirs["plots/composition"] / "family_abundance.pdf",
                bbox_inches="tight")
    fig.savefig(dirs["plots/composition"] / "family_abundance.png",
                dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Export the normalised matrix + the family->group mapping so the
    # figure is reproducible from TSVs alone.
    dens.round(4).to_csv(
        dirs["tables"] / "matrix_species_x_family_EVEsPerMbp.tsv", sep="\t")
    fam_meta[["Family", "Virus_Group", "prev", "total"]].to_csv(
        dirs["tables"] / "family_virus_group_map.tsv", sep="\t", index=False)


def plot_location_stacked(grp, dirs, species_order):
    """Location (exonic/intronic/intergenic) stacked bar, per virus group."""
    for vg, sub in grp.groupby("Virus_Group"):
        sub = sub.set_index("Species_ID").reindex(species_order).dropna(how="all")
        if sub.empty:
            continue
        loc = sub[["Pct_Exonic", "Pct_Intronic", "Pct_Intergenic"]]
        fig, ax = plt.subplots(figsize=(8, 4))
        loc.plot(kind="bar", stacked=True, ax=ax,
                 color=["#e74c3c", "#3498db", "#2ecc71"],
                 edgecolor="white", linewidth=0.4, width=0.8)
        ax.set_ylim(0, 100); ax.set_ylabel("% of EVEs"); ax.set_xlabel("")
        ax.set_title(f"{vg}: genomic location of EVEs", fontweight="bold", loc="left")
        ax.legend(["Exonic", "Intronic", "Intergenic"],
                  bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
        ax.tick_params(axis="x", rotation=35)
        for lbl in ax.get_xticklabels():
            lbl.set_horizontalalignment("right")
        fig.tight_layout()
        safe = vg.replace(" ", "_")
        fig.savefig(dirs["plots/location_te"] / f"location_{safe}.pdf")
        fig.savefig(dirs["plots/location_te"] / f"location_{safe}.png", dpi=300)
        plt.close(fig)


def plot_te_overlap(grp, dirs, species_order):
    """% EVEs with TE overlap per virus group, grouped bars."""
    d = grp.copy()
    d["Species_ID"] = pd.Categorical(d["Species_ID"], categories=species_order, ordered=True)
    d["Virus_Group"] = pd.Categorical(d["Virus_Group"], categories=VG_ORDER, ordered=True)
    fig, ax = plt.subplots(figsize=(10, 5))
    sns.barplot(data=d, x="Species_ID", y="Pct_With_TE_Overlap",
                hue="Virus_Group", palette=VG_COLORS, ax=ax,
                edgecolor="grey", linewidth=0.3)
    ax.set_ylabel("% of EVEs overlapping a TE"); ax.set_xlabel("")
    ax.set_title("EVE co-localisation with transposable elements",
                 fontweight="bold", loc="left")
    ax.tick_params(axis="x", rotation=35)
    for lbl in ax.get_xticklabels():
        lbl.set_horizontalalignment("right")
    ax.legend(title="Virus group", bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
    fig.tight_layout()
    fig.savefig(dirs["plots/location_te"] / "te_overlap.pdf")
    fig.savefig(dirs["plots/location_te"] / "te_overlap.png", dpi=300)
    plt.close(fig)


# ----------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------
def main():
    args = parse_args()
    dirs = make_dirs(args.output_dir)

    grp, fam = load_inputs(args.input_dir)
    gsz = load_genome_sizes(args.genome_sizes)

    # ---- Tables ----
    per_species = per_species_totals(grp, gsz)
    per_species.to_csv(dirs["tables"] / "per_species_totals.tsv", sep="\t", index=False)

    grp.to_csv(dirs["tables"] / "master_group_table.tsv", sep="\t", index=False)

    # Per-family EVE density (same value plotted in
    # plots/composition/family_abundance.png): N_EVEs normalised by genome
    # size in Mbp, inserted right after N_EVEs.
    fam_out = fam.merge(gsz[["Species_ID", "Genome_Size_Mbp"]],
                        on="Species_ID", how="left")
    fam_out.insert(fam_out.columns.get_loc("N_EVEs") + 1, "EVEs_per_Mbp",
                   (fam_out["N_EVEs"] / fam_out["Genome_Size_Mbp"]).round(4))
    fam_out.drop(columns="Genome_Size_Mbp").to_csv(
        dirs["tables"] / "master_family_table.tsv", sep="\t", index=False)

    mat_fam, mat_vgf = family_wide(fam)
    mat_fam.to_csv(dirs["tables"] / "matrix_species_x_family.tsv", sep="\t")
    mat_vgf.to_csv(dirs["tables"] / "matrix_species_x_VG_family.tsv", sep="\t")

    shared = shared_families(fam)
    shared.to_csv(dirs["tables"] / "family_prevalence.tsv", sep="\t", index=False)

    # ---- Long format for R stats ----
    tidy = tidy_long(grp, gsz)
    tidy.to_csv(dirs["tidy_for_R"] / "group_counts_long.tsv", sep="\t", index=False)
    fam_long = (fam.merge(gsz[["Species_ID", "Genome_Size_Mbp"]], on="Species_ID")
                   .rename(columns={"N_EVEs": "N_EVEs",
                                    "Total_Integration_Length_bp": "EVE_bp"}))
    fam_long.to_csv(dirs["tidy_for_R"] / "family_counts_long.tsv", sep="\t", index=False)

    # ---- Plots ----
    if PLOTTING and not args.no_plots:
        sns.set_style("whitegrid")
        species_order = order_species(per_species)

        plot_abundance_lollipops(per_species, dirs)
        plot_grouped_density_log(tidy, dirs)
        plot_composition_100pct(grp, dirs, species_order)
        plot_family_heatmap(mat_fam, dirs, top_n=30)
        plot_presence_absence(mat_fam, dirs)
        plot_family_abundance(mat_fam, fam, gsz, dirs)
        plot_location_stacked(grp, dirs, species_order)
        plot_te_overlap(grp, dirs, species_order)

    print(f"\nDone. Outputs under {dirs['base'].absolute()}")
    print("Next step: run SumEVEs_CrossSpecies_stats_v1.R on tidy_for_R/")


if __name__ == "__main__":
    main()
