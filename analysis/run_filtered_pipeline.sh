#!/usr/bin/env bash
# Run the EVE filtering + cross-species pipeline at several overlap thresholds.
#
# Designed for a Linux/WSL shell (the Python steps use the matplotlib Agg
# backend).
#
#   bash run_filtered_pipeline.sh
#
# Steps per threshold T in {10,30,50}:
#   1. filter_EVEs.py                   <input dir> -> filtered_t{T}/{Species}/{Species}.combined_data.tsv
#   2. SumEVEs_Inside_species_v3.py     per species -> *.summary_table_v3.tsv + *.family_summary.tsv
#   3. SumEVEs_CrossSpecies_v4.py       filtered_t{T} -> Results_t{T}/{tables,tidy_for_R,plots}
#   4. SumEVEs_CrossSpecies_stats_v1.R  Results_t{T} -> Results_t{T}/stats
#
# Configuration via environment variables (all optional):
#   EVE_INPUT_DIR   directory of per-species *.combined_data.tsv from the
#                   detection pipeline. Default: ./Annotated_tables_original,
#                   falling back to ./Annotated_tables.
#   EVE_THRESHOLDS  overlap thresholds, space separated. Default: "10 30 50".
#   EVE_GENOME_SIZES  genome-size table. Default: ./Genome_sizes.tsv.
#   RSCRIPT         path to Rscript for step 4. Default: whatever is on PATH.
#                   On a Windows/WSL split install, point this at the Windows
#                   Rscript.exe, e.g.
#                   RSCRIPT="/mnt/c/Program Files/R/R-4.5.2/bin/Rscript.exe"
#                   (note: Windows Rscript cannot read /mnt/c style paths, so
#                   step 4 is then better run from PowerShell -- the script
#                   prints the exact command if it cannot run it itself).

set -euo pipefail

cd "$(dirname "$0")"
PY="${PYTHON:-python3}"
THRESHOLDS="${EVE_THRESHOLDS:-10 30 50}"
GENOME_SIZES="${EVE_GENOME_SIZES:-Genome_sizes.tsv}"
WIN_RSCRIPT="${RSCRIPT:-}"

# Resolve the input directory: explicit EVE_INPUT_DIR wins, otherwise try the
# two names this directory has used (it was renamed Annotated_tables ->
# Annotated_tables_original at some point, which once left this flag stale and
# aborted step 1 with "no *.combined_data.tsv").
INPUT_DIR=""
if [ -n "${EVE_INPUT_DIR:-}" ]; then
  [ -d "$EVE_INPUT_DIR" ] || { echo "ERROR: EVE_INPUT_DIR '$EVE_INPUT_DIR' is not a directory"; exit 1; }
  INPUT_DIR="$EVE_INPUT_DIR"
else
  for d in Annotated_tables_original Annotated_tables; do
    [ -d "$d" ] && { INPUT_DIR="$d"; break; }
  done
fi
[ -n "$INPUT_DIR" ] || { echo "ERROR: no input directory found. Set EVE_INPUT_DIR, or create ./Annotated_tables_original/"; exit 1; }
[ -f "$GENOME_SIZES" ] || { echo "ERROR: genome size table '$GENOME_SIZES' not found (set EVE_GENOME_SIZES)"; exit 1; }

N_SPECIES=$(ls "$INPUT_DIR"/*.combined_data.tsv 2>/dev/null | wc -l)
echo "### Input: $INPUT_DIR  ($N_SPECIES species)"

echo "### Step 1: filter EVEs at thresholds: ${THRESHOLDS// /, }"
$PY filter_EVEs.py -i "$INPUT_DIR" -o . --thresholds "$(echo "$THRESHOLDS" | tr ' ' ',')"

for T in $THRESHOLDS; do
  FDIR="filtered_t${T}"
  RDIR="Results_t${T}"
  echo
  echo "### Threshold ${T}%  ->  $FDIR / $RDIR"

  echo "## Step 2: within-species summaries"
  for sp_dir in "$FDIR"/*/; do
    [ -d "$sp_dir" ] || continue
    cd_file=$(ls "$sp_dir"*.combined_data.tsv 2>/dev/null | head -1)
    [ -n "$cd_file" ] || { echo "  skip $sp_dir (no combined_data)"; continue; }
    $PY SumEVEs_Inside_species_v3.py -i "$cd_file" -o "$sp_dir"
  done

  echo "## Step 3: cross-species tables/plots"
  $PY SumEVEs_CrossSpecies_v4.py -i "$FDIR" -g "$GENOME_SIZES" -o "$RDIR"

  echo "## Step 4: inferential stats (R) -> $RDIR/stats"
  SDIR="$RDIR/stats"
  if [ -n "$WIN_RSCRIPT" ] && [ -x "$WIN_RSCRIPT" ]; then
    "$WIN_RSCRIPT" SumEVEs_CrossSpecies_stats_v1.R "$RDIR" "$SDIR"
  elif command -v Rscript >/dev/null 2>&1; then
    Rscript SumEVEs_CrossSpecies_stats_v1.R "$RDIR" "$SDIR"
  else
    echo "  Rscript not found. Run step 4 separately, from this directory:"
    echo "    Rscript SumEVEs_CrossSpecies_stats_v1.R $RDIR $SDIR"
    echo "  (set RSCRIPT=/path/to/Rscript to have this script run it for you)"
  fi
done

echo
echo "All thresholds done."
echo "To produce the matching unfiltered baseline, run steps 2-4 directly on an"
echo "unfiltered copy of \$INPUT_DIR (see analysis/README.md)."
