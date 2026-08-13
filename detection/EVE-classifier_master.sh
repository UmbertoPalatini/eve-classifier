#!/bin/bash

################################################################################
# Viral Endogenous Element (EE) Finder Pipeline
# 
# INSTRUCTIONS: Modify the variables below to analyze different viral families
################################################################################

# ============================================================================
# MAIN VARIABLES - MODIFY THESE AS NEEDED
# ============================================================================

# Higher-order viral group to analyze. One database + one run per group.
# The six used in the paper: Adnaviria, Duplodnaviria, Monodnaviria,
# Varidnaviria, Pararnavirae, Riboviria_nonRT
VIRAL_FAMILY="Monodnaviria"

# Species/Genome identifier
SPECIES="Aedes_515"

# Number of threads for BLAST
THREADS=8

# ============================================================================
# DIRECTORY PATHS - MODIFY IF YOUR PATHS ARE DIFFERENT
# ============================================================================

# Resolved automatically from this script's own location - do not edit.
SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/scripts"

# Base directories
BASE_DIR="EDIT WITH YOUR FOLDER"
GENOMES_DIR="${BASE_DIR}/Genomes"
DB_DIR="EDIT WITH DATABASE FOLDER"
RMO_DIR="${BASE_DIR}/RMO_annotations"

# Specific genome files
GENOME_FNA="${GENOMES_DIR}/${SPECIES}.fna"
GENES_GFF="${GENOMES_DIR}/${SPECIES}/${SPECIES}_genes.gff"
EXONS_GFF="${GENOMES_DIR}/${SPECIES}/${SPECIES}_exons.gff"
TE_BED="${RMO_DIR}/${SPECIES}.RMO.cleaned.bed"

# Viral database files.
# VIRAL_DB is the makeblastdb OUTPUT PREFIX (the -out argument), not the source
# FASTA. If you built the database in place with
#   makeblastdb -in Monodnaviria.fasta -dbtype prot -out Monodnaviria
# then the prefix is ".../Monodnaviria" and the .p* index files sit beside it.
VIRAL_DB="${DB_DIR}/${VIRAL_FAMILY}/${VIRAL_FAMILY}"
VIRAL_TAXONOMY="${DB_DIR}/${VIRAL_FAMILY}/${VIRAL_FAMILY}.csv"

# ============================================================================
# INPUT/OUTPUT FILE NAMES (automatically generated from variables above)
# ============================================================================

INPUT_TAX="${SPECIES}.${VIRAL_FAMILY}EEs.tax.tsv"
MERGED_BED="${SPECIES}.${VIRAL_FAMILY}EEs.tax.merged.bed"
MERGED_FASTA="${SPECIES}.${VIRAL_FAMILY}EEs.tax.merged.fasta"
BLASTX_OUT="${SPECIES}.${VIRAL_FAMILY}EEs.tax.merged_viral_blastx.out"
TAX_OUT="${BLASTX_OUT}.tax.tsv"
MERGE_LOG="${SPECIES}.${VIRAL_FAMILY}EEs_merging.log"
# Step 4 derives its own prefix from TAX_OUT by stripping the trailing ".tsv".
ANNOTATED_OUT="${TAX_OUT%.tsv}.intersect_results.annotated.tsv"

# ============================================================================
# PIPELINE EXECUTION
# ============================================================================

echo "================================================================================"
echo "Viral EE Finder Pipeline"
echo "================================================================================"
echo "Viral Family:  ${VIRAL_FAMILY}"
echo "Species:       ${SPECIES}"
echo "Threads:       ${THREADS}"
echo "Input file:    ${INPUT_TAX}"
echo "================================================================================"
echo ""

# Check if input file exists
if [ ! -f "${INPUT_TAX}" ]; then
    echo "ERROR: Input file '${INPUT_TAX}' not found!"
    echo "Please ensure the file exists in the current directory."
    exit 1
fi

# ============================================================================
# Step 1: Tax to merged bed
# ============================================================================
echo "[Step 1/4] Converting taxonomy to merged BED..."
bash ${SCRIPTS_DIR}/1_tax_to_merged_bed_v4.sh \
    -table ${INPUT_TAX} \
    -genome ${GENOME_FNA} \
    > ${MERGE_LOG}

if [ $? -eq 0 ]; then
    echo "  ✓ Complete. Log: ${MERGE_LOG}"
    echo "  ✓ Output: ${MERGED_BED}, ${MERGED_FASTA}"
else
    echo "  ✗ ERROR in Step 1. Check ${MERGE_LOG}"
    exit 1
fi
echo ""

# ============================================================================
# Step 2: Virus BLASTX
# ============================================================================
echo "[Step 2/4] Running viral BLASTX..."
bash ${SCRIPTS_DIR}/2_virus_blastx.sh \
    -query ${MERGED_FASTA} \
    -db ${VIRAL_DB} \
    -threads ${THREADS}

if [ $? -eq 0 ]; then
    echo "  ✓ Complete. Output: ${BLASTX_OUT}"
else
    echo "  ✗ ERROR in Step 2"
    exit 1
fi
echo ""

# ============================================================================
# Step 3: Get taxonomy
# ============================================================================
echo "[Step 3/4] Getting taxonomy information..."
python ${SCRIPTS_DIR}/3_get_taxonomy.py \
    -b ${BLASTX_OUT} \
    -t ${VIRAL_TAXONOMY} \
    -bed ${MERGED_BED}

if [ $? -eq 0 ]; then
    echo "  ✓ Complete. Output: ${TAX_OUT}"
else
    echo "  ✗ ERROR in Step 3"
    exit 1
fi
echo ""

# ============================================================================
# Step 4: Get overlapping with genes, exons, and TEs
# ============================================================================
echo "[Step 4/4] Finding overlaps with annotations..."
python ${SCRIPTS_DIR}/4_intersect_genes-TEs_v3.py \
    -i ${TAX_OUT} \
    -g ${GENES_GFF} \
    -e ${EXONS_GFF} \
    -t ${TE_BED}

if [ $? -eq 0 ]; then
    echo "  ✓ Complete"
else
    echo "  ✗ ERROR in Step 4"
    exit 1
fi
echo ""

# ============================================================================
# PIPELINE COMPLETE
# ============================================================================
echo "================================================================================"
echo "Pipeline completed successfully!"
echo "================================================================================"
echo "Results for ${VIRAL_FAMILY} EEs in ${SPECIES}:"
echo "  - Merged regions: ${MERGED_BED}"
echo "  - BLASTX results: ${BLASTX_OUT}"
echo "  - Taxonomy: ${TAX_OUT}"
echo "  - Annotation overlaps: ${ANNOTATED_OUT}"
echo "================================================================================"