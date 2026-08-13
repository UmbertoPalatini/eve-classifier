# EVE-classifier

[![Shell](https://img.shields.io/badge/bash-4%2B-lightgrey)](https://www.gnu.org/software/bash/)
[![Python](https://img.shields.io/badge/python-%E2%89%A53.9-blue)](https://www.python.org/)
[![R](https://img.shields.io/badge/R-%E2%89%A54.4-276DC3)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

Identification, classification and comparative analysis of **endogenous viral
elements (EVEs)** in mosquito genomes.

It takes a preliminary similarity screen from
[EEfinder](https://github.com/WallauBioinfo/EEfinder), consolidates and
re-validates it into a set of distinct integration events, annotates each with
its host genomic context, applies an explicit overlap-based false-positive
filter, and produces the per-species and cross-species summary tables, plots and
supporting statistics.

This repository is the **general-purpose tool**, maintained at its latest
version. The scripts that build one specific paper's supplementary workbook and
final figures are not here: they are tied to that project's directory layout and
are archived, together with the exact version of this tool used for that paper,
in a separate Zenodo record (see [Relationship to the paper
archive](#relationship-to-the-paper-archive)).

The inferential statistics computed here (burden and composition tests, described
in [analysis/README.md](analysis/README.md#what-comes-out)) support the
qualitative statement that EVE content is comparable across species; they are
supporting analyses.

> **Citation / DOI.** A citation for the associated paper, and the Zenodo DOI for
> this repository, will be added here on publication.


## The two halves

| | What it does | Language |
|---|---|---|
| **[`detection/`](detection/)** | EEfinder output → consolidated, BLASTX-revalidated, taxonomically classified, genomic-context-annotated candidate table (one per species × viral group) | bash + Python |
| **[`analysis/`](analysis/)** | candidate tables → filtered high-confidence EVE set → per-species and cross-species summaries → burden and composition statistics → summary plots | Python + R |

Each half has its own README with full usage:
**[detection/README.md](detection/README.md)** · **[analysis/README.md](analysis/README.md)**

```
EVE-classifier/
├── detection/
│   ├── EVE-classifier_master.sh        # orchestrates steps 1-4
│   └── scripts/
│       ├── 0_extract_genes_exons.py    # optional, once per genome
│       ├── 1_tax_to_merged_bed_v4.sh   # region consolidation
│       ├── 2_virus_blastx.sh           # viral similarity re-validation
│       ├── 3_get_taxonomy.py           # taxonomy assignment
│       ├── 4_intersect_genes-TEs_v3.py # genomic-context annotation
│       └── 5_concatenate_species.py    # per-species table assembly
├── analysis/
│   ├── filter_EVEs.py                  # the overlap filter (TE / characterized exon)
│   ├── SumEVEs_Inside_species_v3.py    # within-species summaries
│   ├── SumEVEs_CrossSpecies_v4.py      # cross-species tables + plots
│   ├── SumEVEs_CrossSpecies_stats_v1.R # Q1 / Q2 inferential statistics
│   ├── run_filtered_pipeline.sh        # runs the above over a threshold sweep
│   └── Genome_sizes.tsv                # genome sizes used for normalisation
├── environment.yml
├── CITATION.cff
└── LICENSE
```


## The pipeline end to end

```
                 genome FASTA + viral protein DBs
                              |
                         [ EEfinder ]                    <- upstream, not in this repo
                              |  *.tax.tsv
   ┌──────────────────────────┴──────────────────────────┐
   │ detection/                                          │
   │  1. consolidate overlapping / nearby candidates      │
   │  2. re-validate by BLASTX against the viral DB       │
   │  3. assign taxonomy from the best BLASTX hit         │
   │  4. intersect with gene / exon / TE annotations      │
   └──────────────────────────┬──────────────────────────┘
                              |  *.annotated.tsv  (per species x viral group)
                              |  concatenated -> {Species}.combined_data.tsv
   ┌──────────────────────────┴──────────────────────────┐
   │ analysis/                                            │
   │  5. filter on TE / characterized-exon overlap        │
   │  6. within-species summaries                         │
   │  7. cross-species tables, matrices, plots            │
   │  8. Q1 burden + Q2 composition statistics            │
   └─────────────────────────────────────────────────────┘
```

**Two methodological points that are easy to miss, and matter for reproducing
the paper's numbers:**

1. **EEfinder's reverse-similarity filter was deliberately switched off.** That
   step (a reciprocal search against NCBI nr, discarding regions that match host
   proteins) also discards genuine, host-like EVEs. False positives are removed
   instead by the explicit, tunable, auditable overlap filter in `analysis/`.
   Running EEfinder with its defaults will *not* reproduce these results — see
   [detection/README.md](detection/README.md#input-from-eefinder).
2. **The overlap filter is positional, not sequence-level.** A candidate is
   removed if it sits inside an annotated TE, regardless of whether its sequence
   is virus-derived. In TE-dense regions (piRNA clusters) authentic EVEs are
   removed along with real artefacts, to a degree that scales with each genome's
   TE content. Consequently TE co-localisation must **not** be read as a
   biological result on the filtered set, and every result is reported across
   thresholds (10/30/50%) *and* against the unfiltered set. See
   [analysis/README.md](analysis/README.md#the-filter-and-its-limits).


## Installation

```bash
conda env create -f environment.yml
conda activate eve-classifier
```

This covers the bash and Python steps. The statistics and figure scripts need
**R ≥ 4.4** with `MASS`, `vegan`, `emmeans`, `ggplot2`, `patchwork`, `ggrepel`,
`dplyr`, `tidyr`, `readr`, `stringr`, `tibble`, `openxlsx`, `scales` and
`svglite` — see [analysis/README.md](analysis/README.md#requirements).


## Not included

- **The viral protein database.** The curated set used in the paper (12,494
  viral species, NCBI Virus, January 2025, partitioned into six higher-order
  viral groups) is too large to version here. It is not currently itemised in
  the paper's data-availability list — **it should be deposited alongside the
  other data, since the detection step cannot be reproduced without it.**
- **Genome assemblies and annotations.** All are public; accessions are listed
  in the paper and in [analysis/README.md](analysis/README.md#species-set).
- **EEfinder itself** — see [WallauBioinfo/EEfinder](https://github.com/WallauBioinfo/EEfinder).
- **Intermediate and result files.** Regenerate them with the scripts here; the
  published tables are in the paper's data archive.


## Relationship to the paper archive

There are two records, with different jobs:

| | Contents | Cite it when |
|---|---|---|
| **This repository** | the pipeline, maintained and versioned going forward | you are using the tool on your own data |
| **Zenodo paper archive** | a frozen snapshot of this pipeline at the version used for the paper, plus the project-specific scripts that built that paper's supplementary workbook and figures | you are reproducing or checking the paper |

The paper-specific scripts are excluded here deliberately: they hardcode a
project directory layout, two of them are one-off data-staging corrections, and
one requires an input file that was assembled by hand and is not redistributable.
They are provenance for a published analysis, not reusable software. The Zenodo
DOI will be added here on publication.


## Citation

If you use this code, please cite the associated paper (details on publication),
together with the tools it depends on:

- **EEfinder** — Dias, Dezordi & Wallau (2024) *Comput Struct Biotechnol J*
  23:3662–3668. doi:10.1016/j.csbj.2024.10.012
- **BLAST+** — Camacho *et al.* (2009) *BMC Bioinformatics* 10:421.
- **bedtools** — Quinlan & Hall (2010) *Bioinformatics* 26:841–842.
- **vegan**, **MASS**, **emmeans** for the statistics (see `analysis/README.md`).

Machine-readable metadata is in [CITATION.cff](CITATION.cff).


## License

MIT License — see [LICENSE](LICENSE).
