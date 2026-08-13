#!/bin/bash

# Function to display usage information
usage() {
    echo "=================================="
    echo "Viral Sequence Similarity Scanner"
    echo "=================================="
    echo "This script screens input FASTA files for similarity to viral sequences using BLASTX by:"
    echo "  1. Running BLASTX with optimized parameters against a viral protein database"
    echo "  2. Producing tabular output for further analysis"
    echo
    echo "Usage: $0 -query <input_fasta> -db <protein_db> [-out <output_file>] [-threads <num_threads>] [-evalue <evalue>]"
    echo "Options:"
    echo "  -query    Input FASTA file to screen for viral similarity"
    echo "  -db       Viral protein database path for BLAST comparison"
    echo "  -out      Output file name (default: <input>_viral_blastx.out)"
    echo "  -threads  Number of threads to use (default: 8)"
    echo "  -evalue   E-value threshold (default: 0.001)"
    echo "  -h        Display this help message"
    echo
    echo "Output file created:"
    echo "  * BLAST tabular output (format 6) containing hits to viral proteins"
    echo
    echo "Note: This script requires BLAST+ to be installed and accessible in PATH."
    exit 1
}

# Default parameter values
THREADS=8
EVALUE=0.001
OUT=""

# Parse command line arguments
while [[ $# -gt 0 ]]; do
    key="$1"
    case $key in
        -query)
            QUERY="$2"
            shift 2
            ;;
        -db)
            DB="$2"
            shift 2
            ;;
        -out)
            OUT="$2"
            shift 2
            ;;
        -threads)
            THREADS="$2"
            shift 2
            ;;
        -evalue)
            EVALUE="$2"
            shift 2
            ;;
        -h|--help)
            usage
            ;;
        *)
            echo "Unknown option: $1"
            usage
            ;;
    esac
done

# Check for required parameters
if [[ -z "$QUERY" || -z "$DB" ]]; then
    echo "ERROR: Required parameters missing."
    usage
fi

# Check if input file exists
if [[ ! -f "$QUERY" ]]; then
    echo "ERROR: Input file '$QUERY' not found."
    exit 1
fi

# Check that a BLAST protein database exists at this prefix.
# -db takes the makeblastdb OUTPUT PREFIX, not a FASTA. Large databases are
# split into volumes (prefix.00.pin, prefix.01.pin, ...), so accept either the
# single-volume (.pin) or multi-volume (.00.pin / .pal) layout.
if ! compgen -G "${DB}.pin" > /dev/null \
   && ! compgen -G "${DB}.*.pin" > /dev/null \
   && ! compgen -G "${DB}.pal" > /dev/null; then
    echo "ERROR: No BLAST protein database found at prefix '$DB'."
    echo "       Expected '${DB}.pin' (or volume/alias files) beside it."
    echo "       Build one with:"
    echo "         makeblastdb -in <proteins.fasta> -dbtype prot -out ${DB}"
    echo "       NOTE: pass the PREFIX here, not the .fasta file."
    exit 1
fi

# Generate output filename if not provided
if [[ -z "$OUT" ]]; then
    # Extract basename from input file
    BASENAME=$(basename "$QUERY" .fasta)
    OUT="${BASENAME}_viral_blastx.out"
fi

echo "=================================="
echo "Viral Sequence Similarity Scanner"
echo "=================================="
echo "Input FASTA: $QUERY"
echo "Viral DB: $DB"
echo "Output file: $OUT"
echo "Threads: $THREADS"
echo "E-value: $EVALUE"
echo "=================================="
echo "Starting BLASTX search..."

# Run BLASTX
blastx -evalue $EVALUE \
       -num_threads $THREADS \
       -outfmt 6 \
       -max_hsps 1 \
       -max_target_seqs 1 \
       -query "$QUERY" \
       -db "$DB" \
       -out "$OUT"

# Check if BLASTX executed successfully
if [[ $? -eq 0 ]]; then
    echo "BLASTX search completed successfully."
    echo "Results saved to: $OUT"
    echo "=================================="
    exit 0
else
    echo "ERROR: BLASTX search failed."
    echo "=================================="
    exit 1
fi