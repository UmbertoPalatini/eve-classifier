# EVE-classifier — filtering, summarisation and statistics

The second half of the pipeline. It takes the annotated candidate tables from
[`../detection/`](../detection/), removes likely false positives with an
explicit overlap filter, summarises the retained EVEs within and across species,
and runs the supporting burden and composition statistics.

```
{Species}.combined_data.tsv                 <- concatenated *.annotated.tsv from ../detection/
        |
        |  filter_EVEs.py                    (per threshold T = 10/30/50)
        v
filtered_t{T}/{Species}/{Species}.combined_data.tsv
        |
        |  SumEVEs_Inside_species_v3.py      (per species)
        v
{Species}.summary_table_v3.tsv + {Species}.family_summary.tsv
        |
        |  SumEVEs_CrossSpecies_v4.py        (per threshold)
        v
Results_t{T}/{tables,tidy_for_R,plots}
        |
        |  SumEVEs_CrossSpecies_stats_v1.R
        v
Results_t{T}/stats/{tables,plots}
```

`run_filtered_pipeline.sh` runs all four steps over the whole threshold sweep.


## Requirements

**Python ≥ 3.9** with `pandas`, `numpy`, `matplotlib`, `seaborn` (see
`../environment.yml`). The Python steps use the matplotlib `Agg` backend and are
intended for a Linux/WSL shell.

**R ≥ 4.4** with:

```r
install.packages(c("MASS", "vegan", "emmeans", "dplyr", "tidyr", "readr",
                   "stringr", "tibble", "ggplot2", "patchwork", "ggrepel",
                   "openxlsx", "scales", "svglite"))
```

`MASS`, `vegan` and `emmeans` are needed for the statistics; `ggplot2`,
`patchwork`, `ggrepel`, `scales` and `svglite` for its plots. `openxlsx` is only
needed by the paper-specific workbook builders, which live in the Zenodo paper
archive rather than here.

> The R version that produced a given result set is recorded in that set's
> `stats/tables/sessionInfo.txt` — consult it rather than relying on any version
> quoted in prose. The Python analysis was developed against pandas 1.x/2.x and
> has since been re-run under pandas 3.0. One silent pandas 3.0 behaviour change was
> found and fixed (`astype(str)` no longer converts missing values to the string
> `"nan"`, which broke the `Unclassified` family relabelling and shifted the
> diversity statistics). The fix — `fillna("").astype(str)` in
> `SumEVEs_Inside_species_v3.py` — works on both pandas generations. **After any
> environment change, re-run and confirm that unchanged species reproduce their
> previous numbers exactly.**


## The filter, and its limits

`filter_EVEs.py` implements the paper's high-confidence EVE definition. At
threshold `T`, a candidate is **removed** if:

- `tes_overlap_pct > T` (it sits inside an annotated transposable element), **or**
- `exons_overlap_pct > T` **and** the overlapped exon belongs to a *characterized*
  gene.

Equivalently, `KEEP = (NOT te_overlap) AND (NOT characterized_exon_overlap)`.

Three design decisions, each deliberate:

1. **Exon overlap, not whole-gene overlap.** A gene span subsumes its introns,
   so `genes_overlap_pct` is 100% for *every* intronic EVE — a gene-level filter
   would delete all intronic EVEs, which are genuine non-coding insertions, not
   artefacts. `exons_overlap_pct` is 0 for intronic and >0 only for coding
   overlap, so it targets the real artefact mode.
2. **Uncharacterized genes rescue the exon criterion only.** Uncharacterized
   `LOC` models are frequently EVE/TE-derived ORFs miscalled as genes, so an EVE
   over such an exon is exempt from the exon criterion. A TE overlap above
   threshold still removes it. "Characterized" means the product description is
   non-empty, not `none`, and does not contain any `--uncharacterized-terms`
   (default: `uncharacterized`).
3. **The threshold is swept**, default 10/30/50, primary **30**. The entire
   downstream chain is re-run at each, plus unfiltered, so conclusions can be
   shown to be robust to an otherwise arbitrary cutoff.

> ### The caveat that must travel with any result from this filter
>
> **The TE criterion is positional, not sequence-level.** In TE-dense loci such
> as piRNA clusters, authentic EVEs sit physically embedded among TEs and are
> removed along with real artefacts. The filter is a conservative surrogate for
> the omitted reverse-similarity step, and it **over-removes real EVEs to a
> degree that scales with each genome's TE content**.
>
> Consequences, all of which the paper observes:
> - TE co-localisation is **not** interpreted as a biological result on the
>   filtered set.
> - Retention differences between viral groups are **filter behaviour, not
>   biology**. Pararnavirae is dominated by Metaviridae and Retroviridae, which
>   *are* retroelements, so their near-total removal is the filter working as
>   designed — never evidence that mosquitoes lack retroviral EVEs.
> - Because per-assembly RepeatMasker quality drives how much each species
>   loses, removal fractions must not be compared across species as biology.
> - Results should be examined at all three thresholds, and against the
>   unfiltered set, before any of them is trusted. The pipeline is built to make
>   that cheap: `run_filtered_pipeline.sh` sweeps the thresholds, and the same
>   chain runs unchanged on an unfiltered input directory.


## Counting basis — the trap

`filter_EVEs.py` reports in **BLASTX-row** units. Everywhere else, one EVE = one
unique `qseqid` after best-hit dedup (highest bitscore, ties broken by lowest
e-value).

The conversion is exact — overlap percentages are properties of the merged
region, so all rows of one EVE share identical values, the filter never splits an
EVE, and filtering commutes with dedup — but the two unit systems give different
totals and must not be mixed. Any table regenerated from `filter_EVEs.py` comes
back in row units and needs dedup applied **first**. If you build summary tables
downstream of the filter, apply the dedup yourself and check the totals against
the per-species summaries before using them.

Related: **do not roll the family table up by virus group.** The `Unclassified`
family spans groups and is labelled `mixed`; rolling it up strands those EVEs.
Use the EVE-level `filter_fates_by_group` table instead.


## Usage

### Everything at once

```bash
export EVE_INPUT_DIR=/path/to/per_species_combined_data
bash run_filtered_pipeline.sh
```

Configuration, all optional environment variables:

| Variable | Default | Meaning |
|---|---|---|
| `EVE_INPUT_DIR` | `./Annotated_tables_original`, then `./Annotated_tables` | directory of per-species `*.combined_data.tsv` |
| `EVE_THRESHOLDS` | `10 30 50` | overlap thresholds to sweep |
| `EVE_GENOME_SIZES` | `./Genome_sizes.tsv` | genome-size table |
| `PYTHON` | `python3` | Python interpreter |
| `RSCRIPT` | first `Rscript` on `PATH` | Rscript for step 4 |

To produce the unfiltered baseline the paper compares against, run steps 2–4
directly on an unfiltered copy of the input directory (skip `filter_EVEs.py`).

### Step by step

```bash
# 1. filter
python3 filter_EVEs.py -i <input_dir> -o . --thresholds 10,30,50

# 2. within-species summaries (once per species per threshold).
#    NOTE: filter_EVEs.py names its output directories and files by Species_ID,
#    not by the binomial used for the input file. Aedes_aegypti.combined_data.tsv
#    goes in; filtered_t30/Aedes_515/Aedes_515.combined_data.tsv comes out.
python3 SumEVEs_Inside_species_v3.py \
    -i filtered_t30/Aedes_515/Aedes_515.combined_data.tsv \
    -o filtered_t30/Aedes_515/

# 3. cross-species tables, matrices and plots
python3 SumEVEs_CrossSpecies_v4.py -i filtered_t30 -g Genome_sizes.tsv -o Results_t30

# 4. inferential statistics
Rscript SumEVEs_CrossSpecies_stats_v1.R Results_t30 Results_t30/stats
```

`filter_EVEs.py` also accepts `--exon-threshold` / `--te-threshold` to set the
two criteria independently, and `--uncharacterized-terms` to change what counts
as an uncharacterized gene product.


## What comes out

**`filter_EVEs.py`** — `filtered_t{T}/{Species}/{Species}.combined_data.tsv`
(retained rows, all columns preserved) and `filtered_t{T}/filter_report.tsv`
(per-species impact, in row units — see *Counting basis*).

**`SumEVEs_Inside_species_v3.py`**, per species:
- `{Species}.summary_table_v3.tsv` — one row per virus group: EVE count, total
  integration length, length statistics, unique family/genus/species counts,
  location breakdown, gene/exon/TE overlap counts and percentages.
- `{Species}.family_summary.tsv` — one row per (virus group × family).

Empty `Family` values are relabelled `Unclassified`, kept for totals
reconciliation, and excluded from diversity counts so they cannot inflate it.
Family-level totals are asserted to reconcile with group-level totals.

**`SumEVEs_CrossSpecies_v4.py`** — under `-o`:
- `tables/per_species_totals.tsv` — one row per species: total EVEs, total bp,
  **EVEs/Mbp**, **% genome occupancy**, group/family counts, and location and
  overlap breakdowns. Percentages are recomputed from summed counts, **not**
  averaged across virus groups — group sizes span orders of magnitude, so
  averaging would over-weight the tiny groups.
- `tables/master_group_table.tsv`, `tables/master_family_table.tsv` (the latter
  includes per-family `EVEs_per_Mbp`).
- `tables/matrix_species_x_family.tsv`, `tables/matrix_species_x_VG_family.tsv`
  — wide matrices for ordination.
- `tables/family_prevalence.tsv` — every family with the species carrying it.
- `tidy_for_R/group_counts_long.tsv`, `tidy_for_R/family_counts_long.tsv` — the
  R script's inputs.
- `plots/{abundance,composition,location_te}/`. A `plots/diversity/` directory
  is created but left empty — the diversity figures come from the R script.

> **`--no-plots` has a side effect.** Two *tables*,
> `tables/matrix_species_x_family_EVEsPerMbp.tsv` and
> `tables/family_virus_group_map.tsv`, are written from inside the plotting
> code, so `--no-plots` (or a missing matplotlib/seaborn) silently omits them.
> Downstream re-plotting needs both. Run the cross-species step with plotting
> enabled.

**`SumEVEs_CrossSpecies_stats_v1.R`** — under `<out_dir>/tables/` and `plots/`:

*Q1 — burden.* `Q1_pairwise_NB_rate_ratio.tsv` is the main test: for each species
pair, `glm.nb(N_EVEs ~ Species_ID + Virus_Group + offset(log Mbp))` on that
pair's 12-row subset; the species coefficient is the log rate ratio, BH-FDR
corrected across all pairs. Negative binomial handles the overdispersion that
makes a Poisson test give artificially small p-values; blocking on virus group
stops one dominant group driving the result. Also
`Q1_per_species_rate_estimates.tsv` (EVEs/Mbp with exact-Poisson, quasi-Poisson
and bootstrap CIs), `Q1_nbGLM_per_group.tsv`, `Q1_occupancy_bootstrap.tsv`, and
`Q1_forest_rate.pdf`.

`Q1_pairwise_tukey.tsv` is also written — emmeans Tukey contrasts computed
per virus group from the per-group NB-GLM. It is a **secondary** output, not the
headline pairwise test: it inherits the per-group model's convergence problems on
the sparse groups. Use `Q1_pairwise_NB_rate_ratio.tsv`.

*Q2 — composition.* `Q2_chisq_summary.tsv` + `Q2_chisq_residuals.tsv`
(Monte-Carlo chi-square, B = 10,000, standardized residuals flagged at |z| > 2),
`Q2_braycurtis_pairwise.tsv`, `Q2_diversity.tsv` (Shannon/Simpson with bootstrap
CIs, B = 2000), plus `Q2_pcoa.pdf`, `Q2_shannon.pdf`, `Q2_dendro_jaccard.pdf`.

Seed is fixed (`set.seed(42)`), and `tables/sessionInfo.txt` records the R
version and package versions of the run — check it to see exactly what produced a
given result set.

### Reading the statistics honestly

- **The Monte-Carlo chi-square p-value floors at `9.999e-05` for B = 10,000.**
  That is the floor, not an exact p — never quote it as one.
- **Non-convergence on sparse virus groups is expected**, and is itself a
  finding: `iteration limit reached` warnings on the sparse groups mean those
  groups are too sparse or too uniform for a species effect to be detectable.
- **PERMANOVA is a stub** in the R script — it is not run and not reportable
  with one genome per species.
- **Two tests were deliberately dropped and should not be resurrected:** a
  per-species Poisson test against all others pooled (assumes independence when
  EVEs are massively overdispersed, and pooling the focal species against a
  reference that contains it is circular — it gave implausibly tiny p-values for
  every species); and an omnibus NB-GLM on totals (composition variance swamps
  the marginal species effect, and it asks whether one species is uniformly
  elevated across all groups, which is not the question).
- With n = 1 genome per species, no test substitutes for biological replication.
  The pairwise NB test is the most defensible frame available; everything else is
  descriptive.


## Species set

Eleven mosquito genomes. `Species_ID` is the join key everywhere — it must match
`Genome_sizes.tsv` exactly, or that species is silently dropped from the
cross-species join.

| Species | `Species_ID` | Accession | Size (Gb) | Blood feeding |
|---|---|---|---|---|
| *Aedes aegypti* | `Aedes_515` | GCF_002204515.2 | 1.28 | yes |
| *Aedes albopictus* | `Albopictus_485` | GCF_035046485.1 | 1.34 | yes |
| *Armigeres subalbatus* | `Armigeres_115` | GCF_024139115.2 | 1.34 | yes |
| *Culex pipiens* | `CulexPip_865` | GCF_016801865.2 | 0.566 | yes |
| *Culex quinquefasciatus* | `CulexQui_765` | GCF_015732765.1 | 0.573 | yes |
| *Sabethes cyaneus* | `Sabethes_655` | GCF_943734655.1 | 0.676 | yes |
| *Uranotaenia lowii* | `Uranotaenia_155` | GCF_029784155.1 | 1.08 | yes |
| *Wyeomyia smithii* | `Wyeomyia_165` | GCF_029784165.1 | 0.77 | variable |
| *Malaya genurostris* | `Malaya_185` | GCF_030247185.1 | 0.83 | no |
| *Topomyia yanbarensis* | `Topomyia_195` | GCF_030247195.1 | 1.17 | no |
| *Toxorhynchites rutilus* | `Toxorhynchites_135` | GCF_029784135.1 | 0.90 | no |

Feeding mode follows the paper. Note that *Sabethes cyaneus* is a **blood
feeder phylogenetically embedded among non-blood-feeding genera** — it is the
paper's phylogenetic control, not a non-blood-feeder — and *Uranotaenia lowii*
is the frog-biting blood feeder. *Wyeomyia smithii* is a variable blood feeder;
the colony sequenced here does not blood feed. The three lineages that
convergently lost blood feeding are *Malaya*, *Topomyia* and *Toxorhynchites*.

Genome sizes are `##sequence-region` sums from the RefSeq GFFs, which agree with
this project's genome-size table for every species. **Verify each against its
NCBI Assembly record before publication** — that check is still outstanding.

`Species_ID` is `{name tag}_{trailing digits of the accession}`. The tag is
usually the genus, but not always: `Albopictus_485` uses the specific epithet,
and the two *Culex* use genus+epithet abbreviations (`CulexPip_865`,
`CulexQui_765`) to keep them distinct.

*Anopheles gambiae* was screened but is **excluded**: detection output exists,
but it has no gene or TE annotation in this dataset (0% TE / gene / exon
overlap on every row), so the filter and the genomic-context analysis cannot be
applied to it.

**Six higher-order viral groups** partition the search: `Adnaviria`,
`Duplodnaviria`, `Monodnaviria`, `Varidnaviria`, `Pararnavirae`,
`Riboviria nonRT`.

> These are **not** "domains". Adnaviria, Duplodnaviria, Monodnaviria and
> Varidnaviria are ICTV **realms**; *Pararnavirae* is a **kingdom** within
> *Riboviria*; "Riboviria nonRT" (non-reverse-transcribing *Riboviria*) is not an
> ICTV rank at all. "Higher-order viral groups" is the correct collective term.


## Paper-specific scripts are not in this repository

The scripts that built one particular paper's supplementary workbook and final
figures are archived separately, in that paper's Zenodo record, together with a
frozen snapshot of this pipeline at the version used for it.

They are excluded here on purpose. They hardcode a project directory layout;
two of them are one-off data-staging corrections that are only correct when run
in a specific order against specific input; one needs a workbook that was
assembled by hand and is not redistributable; and its verification script asserts
facts about that project's folders, so it cannot run green from a clean checkout.
They are provenance for a published analysis, not reusable software.

What that archive additionally documents, and is worth knowing if you are
comparing your own output against the published tables:

- **`genes_product` may need patching.** For two of the paper's species the
  genomic-context step emitted bare `LOC` identifiers in `genes_product` instead
  of the GFF `product=` description. The published tables carry the descriptive
  names. This is an annotation-only difference: `filter_EVEs.py` decides
  "characterized" from `exons_product`, which is unaffected, and the filtered EVE
  set is identical either way.
