# EVE-classifier — detection and annotation

A four-step pipeline that turns a preliminary set of candidate endogenous viral
elements (EVEs) from [EEfinder](https://github.com/WallauBioinfo/EEfinder) into a
consolidated, BLASTX-revalidated, taxonomically classified table annotated with
genomic context (gene / exon / transposable-element overlap).

This directory covers **detection and annotation only**. The overlap-based
false-positive filter, the per-species and cross-species summarisation and the
inferential statistics are the second half of the pipeline and live in
[`../analysis/`](../analysis/).


## Why this pipeline

EEfinder's initial screen is a fast protein-similarity search and, like any
single-pass similarity search, returns candidates that need consolidation and
re-validation before they can be trusted as distinct integration events:

- **The same integration is often hit more than once**, by overlapping
  alignments to different viral proteins or genera. Step 1 collapses overlapping
  candidates to the single longest region per locus, so one integration is
  represented once rather than once per hit.
- **Fragmented hits to the same virus can also appear as separate nearby
  candidates.** Step 1 merges regions that lie within 30 bp of one another, but
  *only* when they already share the same viral genus in EEfinder's preliminary
  taxonomy — candidates with an unresolved (`Unclassified` / `Unknown`) genus are
  left un-merged, so two genuinely distinct, unclassified integrations are never
  silently joined.
- **A preliminary hit is not the same as a validated one.** Every merged region
  is re-extracted as sequence and re-screened with a dedicated BLASTX search
  against the relevant viral protein database, and final taxonomy is assigned
  from that hit — not from EEfinder's preliminary call. This is what
  "re-validation" means in the step names below.
- **Genomic context matters as much as viral similarity.** Step 4 intersects
  every validated candidate with the host's gene, exon and (optionally)
  transposable-element annotations, so that the downstream overlap filter can be
  applied consistently across species.

**Order matters.** Consolidation happens *first*, then BLASTX re-validation,
then taxonomy transfer. Merging after validation would let a single mis-assigned
hit determine the taxonomy of a whole merged span.


## Input from EEfinder

Step 1 consumes EEfinder's taxonomy table, `{SPECIES}.{VIRAL_GROUP}EEs.tax.tsv`.

> ### Two things you must match to reproduce the paper
>
> **1. The reverse-similarity filter was deliberately switched off.** EEfinder's
> reciprocal search against NCBI nr discards regions that also match host
> proteins — which removes genuine, host-like EVEs along with artefacts. This
> pipeline omits it and instead removes false positives downstream with the
> explicit overlap filter in [`../analysis/`](../analysis/). **Running EEfinder
> with its default settings will produce a different candidate set.**
>
> ⚠ The exact EEfinder version and command line used to generate the candidate
> tables are **not recorded in this repository**. Consult EEfinder's own
> documentation for the flag that disables the reverse-similarity step, and
> record the version you use. Reproducing the paper's candidate set exactly
> requires this information; treat it as an open item.
>
> **2. Columns are read by position, not by name.** `1_tax_to_merged_bed_v4.sh`
> expects, after a single header line:
>
> | Column | Content |
> |---|---|
> | `$1` | region coordinates, formatted `<seqid>:<start>-<end>` |
> | `$2` | strand |
> | `$7` | genus (EEfinder's **preliminary** taxonomy) |
>
> The genus in `$7` is used *only* to decide which regions may be
> proximity-merged; it is never carried into the final output. A different
> EEfinder version, or a re-ordered table, will silently mis-group candidates —
> check your table's column order before the first run.

**Coordinate convention.** Step 1 writes the start value from `$1` into BED
unchanged (treating it as 0-based), while step 4 re-parses the same string as
1-based and subtracts 1. The two therefore differ by 1 bp.

The consequence is confined to length arithmetic and is constant per region:
step 4's `integration_length` is `end - start + 1`, one bp longer than the
sequence step 1 actually extracted, so any total integration length and the
derived genome-occupancy percentage are inflated by 1 bp per EVE (parts per
thousand at typical EVE lengths, and identical across species so it cannot bias
a comparison). Overlap percentages are unaffected in kind, though the gene/exon
denominators use `end - start` while the TE denominator uses `end - start + 1`.
No EVE count, taxonomic assignment or location classification is affected. This
is documented so the discrepancy is not mistaken for a bug.


## Installation

```bash
conda env create -f ../environment.yml
conda activate eve-classifier
```

Requires `bedtools`, `BLAST+`, Python ≥ 3.9 with `pandas`, and an `awk`
supporting `length()` on arrays (**gawk**, or mawk ≥ 1.3.4 — the original POSIX
awk will not work; step 1 checks for this and stops if it is missing).

No tool version was pinned during development. `environment.yml` installs
current bioconda/conda-forge releases; if you know the exact versions used to
produce results you intend to publish, pin them there.


## Preparing the viral protein database

Step 2 expects a **pre-built BLAST database**, and `-db` takes the database
**prefix**, not a FASTA file:

```bash
makeblastdb -in Monodnaviria.fasta -dbtype prot -out Monodnaviria
```

That writes `Monodnaviria.p*` beside the FASTA, and the prefix to use is
`Monodnaviria`. Set `VIRAL_DB` to that prefix, and `VIRAL_TAXONOMY` to a CSV of
per-accession taxonomy metadata for the same proteins (it must contain a column
named `Accession` or `sseqid`, matching the BLASTX subject IDs).

The curated database used in the paper (12,494 viral species, NCBI Virus,
January 2025, partitioned into six higher-order viral groups) is not included
here and is not currently itemised in the paper's data-availability list. It
must be deposited for the detection step to be reproducible.


## Usage

### 1. Configure

Edit the variables at the top of `EVE-classifier_master.sh`:

```bash
# Higher-order viral group to analyze. One database + one run per group.
# The six used in the paper: Adnaviria, Duplodnaviria, Monodnaviria,
# Varidnaviria, Pararnavirae, Riboviria_nonRT
VIRAL_FAMILY="Monodnaviria"
SPECIES="Aedes_515"           # Genome identifier
THREADS=8                     # Number of threads for BLAST

# Base directories
BASE_DIR="EDIT WITH YOUR FOLDER"
GENOMES_DIR="${BASE_DIR}/Genomes"
DB_DIR="EDIT WITH DATABASE FOLDER"
RMO_DIR="${BASE_DIR}/RMO_annotations"

# Specific genome files — must follow this naming convention per species
GENOME_FNA="${GENOMES_DIR}/${SPECIES}.fna"
GENES_GFF="${GENOMES_DIR}/${SPECIES}/${SPECIES}_genes.gff"
EXONS_GFF="${GENOMES_DIR}/${SPECIES}/${SPECIES}_exons.gff"
TE_BED="${RMO_DIR}/${SPECIES}.RMO.cleaned.bed"

# Viral database — PREFIX (the makeblastdb -out argument), not the FASTA
VIRAL_DB="${DB_DIR}/${VIRAL_FAMILY}/${VIRAL_FAMILY}"
VIRAL_TAXONOMY="${DB_DIR}/${VIRAL_FAMILY}/${VIRAL_FAMILY}.csv"
```

`SCRIPTS_DIR` is resolved automatically from the script's own location — you do
not need to set it, and the repository can be cloned anywhere.

`GENES_GFF` and `EXONS_GFF` can be produced from a full GFF3 with the optional
`0_extract_genes_exons.py` helper (Step 0 below). `TE_BED` is a
RepeatMasker/RepeatModeler-derived BED of transposable elements; if you don't
have one, drop `-t` from the Step 4 call — the TE columns are simply omitted.

### 2. Run

Place the EEfinder taxonomy table in your working directory as
`${SPECIES}.${VIRAL_FAMILY}EEs.tax.tsv`, then:

```bash
bash EVE-classifier_master.sh
```

Each step is gated on the previous one's exit status — the pipeline stops and
reports which step failed rather than continuing on bad input.

### 3. Concatenate, once per species

Run the pipeline once per species × viral group, then concatenate that species'
six per-group `*.annotated.tsv` files into a single `{Species}.combined_data.tsv`,
which is the input to [`../analysis/`](../analysis/).

Use [`scripts/5_concatenate_species.py`](scripts/5_concatenate_species.py):

```bash
# one species
python3 scripts/5_concatenate_species.py \
    -i original_tables/Aedes_aegypti \
    -o Annotated_tables/Aedes_aegypti.combined_data.tsv \
    --species Aedes --species-id Aedes_515

# every species at once (one subdirectory per species)
python3 scripts/5_concatenate_species.py \
    --batch original_tables -o Annotated_tables \
    --species-map species_map.tsv
```

It row-binds the per-group files, refusing to continue if their column sets
differ, and adds four columns: `species` (genus name), `species_id` (the join
key used everywhere downstream), `virus_group` (which group the rows came from),
and `source_file` (provenance — the file each row came from).

Two things it is strict about, because both fail silently otherwise:

- `species_id` must match the `Species_ID` column of the genome-size table in
  `../analysis/Genome_sizes.tsv` **exactly**, or the species is dropped from the
  cross-species join. The script prints the values it wrote so you can check.
- `virus_group` is written in **space** form (`Riboviria nonRT`), not the
  underscore form used in filenames, because
  `../analysis/SumEVEs_CrossSpecies_v4.py` keys its group ordering and colour
  palette on the space form.

> **On reproducing the published tables.** For the paper this concatenation was
> done inline rather than by a script; this script was written afterwards to
> close that gap, and reproduces the published per-species tables row for row on
> all ten species. It passes every field through as text exactly as step 4 wrote
> it, so numeric formatting is preserved verbatim rather than normalised
> (a bitscore written `309.0` upstream stays `309.0`); every downstream consumer
> coerces these numerically and the filtered EVE set is unaffected.


## Pipeline steps

### Step 0 (optional, once per genome) — `0_extract_genes_exons.py`

Extracts `gene` and `exon` feature lines from a full GFF3 annotation into the
separate `GENES_GFF` / `EXONS_GFF` files Step 4 expects. Not called by the master
script — run manually once per genome:

```bash
python scripts/0_extract_genes_exons.py annotation.gff3 \
    --genes Aedes_515_genes.gff --exons Aedes_515_exons.gff
```

### Step 1 — Region consolidation (`1_tax_to_merged_bed_v4.sh`)

```bash
bash scripts/1_tax_to_merged_bed_v4.sh -table <input_tax.tsv> -genome <genome.fna>
```

1. Converts the taxonomy table to BED, embedding each candidate's preliminary
   genus in the name field.
2. Merges *all* overlapping regions regardless of genus, keeping the longest.
3. Merges regions within 30 bp of each other, but only within the same genus
   (`Unclassified`/`Unknown` genera are exempt).
4. Extracts the merged regions' sequences with `bedtools getfasta`.

Outputs `<input>.merged.bed` and `<input>.merged.fasta`.

### Step 2 — Viral similarity re-validation (`2_virus_blastx.sh`)

```bash
bash scripts/2_virus_blastx.sh -query <merged.fasta> -db <viral_db_prefix> \
    [-out <output.out>] [-threads 8] [-evalue 0.001]
```

Runs `blastx -evalue 0.001 -max_hsps 1 -max_target_seqs 1 -outfmt 6`, retaining
one hit per query.

> **Note on `-max_target_seqs 1`.** BLAST returns the first hit that passes
> threshold, which is not guaranteed to be the highest-scoring one
> ([Shah *et al.* 2018](https://doi.org/10.1093/bioinformatics/bty833)). This is
> what was used to produce the published results and is recorded here for
> transparency. If you are adapting this pipeline, prefer
> `-max_target_seqs 5` and select the best hit explicitly by bitscore.

### Step 3 — Taxonomy assignment (`3_get_taxonomy.py`)

```bash
python scripts/3_get_taxonomy.py -b <blastx.out> -t <taxonomy.csv> [-bed <merged.bed>]
```

Merges the BLASTX hits with the taxonomy metadata table (final taxonomy comes
from the BLASTX hit, not EEfinder's preliminary call). With `-bed`, also reports
which candidate regions had no BLASTX hit at all, writing hit/no-hit counts and
the missing IDs to `<blastx.out>.log`.

### Step 4 — Genomic-context annotation (`4_intersect_genes-TEs_v3.py`)

```bash
python scripts/4_intersect_genes-TEs_v3.py -i <tax.tsv> -g <genes.gff> \
    -e <exons.gff> [-t <te.bed>]
```

Intersects every candidate (parsed from its `qseqid` coordinates) against the
gene and exon GFFs and, if `-t` is supplied, a transposable-element BED, via
`bedtools intersect -wa -wb -loj`. Classifies each candidate's location as
`exonic` / `intronic` / `intergenic` and computes per-feature overlap
percentages. Writes `<prefix>.intersect_results.annotated.tsv` plus a `.log`.

> The log contains a diagnostic section headed **"Candidates with high gene
> overlap"** (>75% of the candidate inside a gene span). This is *not* the
> paper's "high-confidence EVE set", which is defined in the opposite direction —
> candidates *retained* because they overlap TEs or characterized exons by
> **≤ 30%**. See [`../analysis/`](../analysis/).


## Inputs

| File | Produced by | Format |
|---|---|---|
| EEfinder taxonomy table | EEfinder (upstream; reverse-similarity filter off) | TSV — see [Input from EEfinder](#input-from-eefinder) |
| Reference genome | — | FASTA |
| Gene / exon GFFs | `0_extract_genes_exons.py`, or your own GFF3 subset | GFF3 |
| Transposable-element BED (optional) | RepeatMasker/RepeatModeler + cleanup | BED |
| Viral protein database + taxonomy CSV | Curated separately (see above) | BLAST DB prefix + CSV with `Accession`/`sseqid` |


## Output

The final table from Step 4 contains, per candidate EVE:

- Genomic coordinates and integration length
- BLASTX similarity metrics (percent identity, e-value, bitscore, …)
- Final viral taxonomy (family, genus, species) from the BLASTX hit
- Location classification (exonic / intronic / intergenic) and gene / exon / TE
  overlap percentages

Intermediate files from each step (`*.merged.bed`, `*.merged.fasta`,
`*_blastx.out`, `*.tax.tsv`, `*.log`) are also retained.


## Notes

- Merging is genus-aware: regions are only proximity-merged if they already
  share the same preliminary viral genus, and unresolved-genus candidates are
  never proximity-merged.
- The taxonomy CSV must contain a column named `Accession` or `sseqid` matching
  the BLASTX subject IDs.
- Strand is not preserved through the merge; sequences are extracted from the
  plus strand and BLASTX searches all six frames, so this does not affect
  results.
