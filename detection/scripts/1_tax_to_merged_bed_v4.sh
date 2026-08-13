#!/bin/bash
#
# EXPECTED INPUT (-table): the EEfinder "<...>.tax.tsv" taxonomy table.
# Columns are read BY POSITION, so a different EEfinder version or a
# re-ordered table will silently produce wrong genera:
#
#   $1  region coordinates, formatted "<seqid>:<start>-<end>"
#   $2  strand
#   $7  genus (EEfinder's PRELIMINARY taxonomy; used only to decide which
#       regions may be proximity-merged, never carried into the final output)
#
# A header line is expected and skipped (awk NR>1).
#
# COORDINATE CONVENTION: the start value in $1 is written into the BED file
# unchanged, i.e. the coordinates in the EEfinder table are treated as
# half-open/0-based here. Downstream, 4_intersect_genes-TEs_v3.py re-parses the
# same "<seqid>:<start>-<end>" string as 1-based and subtracts 1. The two
# conventions therefore differ by 1 bp. The offset is constant across every
# region and every species, so it does not affect counts, overlaps or any
# comparison; it is documented here so the discrepancy is not mistaken for a bug.
#
# REQUIREMENTS: bedtools, and an awk supporting length() on arrays
# (gawk or mawk >= 1.3.4; the original/POSIX awk will NOT work).

# Default values
INPUT_FILE=""
GENOME_FASTA=""

# Function to display usage information
usage() {
    echo "=================================="
    echo "Tax Table to FASTA Converter v4"
    echo "=================================="
    echo "This script processes a tax.tsv table produced with eefinder by:"
    echo "  1. Converting it to BED format"
    echo "  2. Merging ALL overlapping regions (keeps longest, regardless of genus)"
    echo "  3. Merging nearby regions (<30bp apart) within SAME genus (creates merged span)"
    echo "  4. Extracting sequences from a reference genome"
    echo
    echo "Usage: $0 -table <input_table_file> -genome <genome_fasta_file>"
    echo "Options:"
    echo "  -table    Input tax table file to process"
    echo "  -genome   Reference genome FASTA file"
    echo "  -h        Display this help message"
    echo
    echo "Output files created:"
    echo "  * <input>.merged.bed - Final merged BED file"
    echo "  * <input>.merged.fasta - FASTA sequences from merged regions"
    echo
    echo "Note: This script requires bedtools to be installed."
    exit 1
}

# Parse command line options
while [[ "$#" -gt 0 ]]; do
    case $1 in
        -table)
            if [[ -n "$2" && "$2" != -* ]]; then
                INPUT_FILE="$2"
                shift 2
            else
                echo "Error: Argument for $1 is missing" >&2
                usage
            fi
            ;;
        -genome)
            if [[ -n "$2" && "$2" != -* ]]; then
                GENOME_FASTA="$2"
                shift 2
            else
                echo "Error: Argument for $1 is missing" >&2
                usage
            fi
            ;;
        -h)
            usage
            ;;
        *)
            echo "Unknown parameter: $1" >&2
            usage
            ;;
    esac
done

# Check if required files are provided
if [ -z "$INPUT_FILE" ] || [ -z "$GENOME_FASTA" ]; then
    echo "Error: Both input table file and genome FASTA file are required" >&2
    usage
fi

# Check if input files exist
if [ ! -f "$INPUT_FILE" ]; then
    echo "Error: Input table file '$INPUT_FILE' does not exist" >&2
    exit 1
fi

if [ ! -f "$GENOME_FASTA" ]; then
    echo "Error: Genome FASTA file '$GENOME_FASTA' does not exist" >&2
    exit 1
fi

# Check if bedtools is installed
if ! command -v bedtools &> /dev/null; then
    echo "Error: bedtools is not installed or not in PATH."
    echo "Please install bedtools or add it to your PATH."
    exit 1
fi

# This script uses length(array), which is a gawk/mawk extension and is NOT in
# POSIX awk. Under an awk that lacks it, the overlap and proximity grouping
# silently mis-handles multi-member groups, so fail loudly instead.
if ! awk 'BEGIN{a[1]=1; a[2]=2; if (length(a) != 2) exit 1}' 2>/dev/null; then
    echo "Error: your 'awk' does not support length() on arrays."
    echo "Please install gawk (conda install -c conda-forge gawk) and ensure it"
    echo "is first on PATH, or use mawk >= 1.3.4."
    exit 1
fi

#--------------------------
# Step 1: Convert tax table to BED format with genus information
#--------------------------
echo "Step 1: Converting tax table to BED format..."

# Output file names
MERGED_BED="${INPUT_FILE%.*}.merged.bed"
OUTPUT_FASTA="${MERGED_BED%.*}.fasta"

# Create temporary directory
TEMP_DIR="${INPUT_FILE%.*}.temp_merge"
mkdir -p "$TEMP_DIR"

# Create a BED file from the table with genus in name field (skip header)
# Format: chrom start end name|genus score strand
awk -F'\t' 'NR>1 {
    split($1, coords, ":");
    chrom = coords[1];
    split(coords[2], pos, "-");
    start = pos[1];
    end = pos[2];
    strand = $2;
    name = $1;
    genus = $7;
    score = 0;
    
    # Embed genus in the name field for tracking
    print chrom"\t"start"\t"end"\t"name"|"genus"\t"score"\t"strand;
}' "$INPUT_FILE" | bedtools sort > "$TEMP_DIR/initial.bed"

initial_count=$(wc -l < "$TEMP_DIR/initial.bed")
echo "Created initial BED file with $initial_count regions"

#--------------------------
# Step 2: Merge ALL overlapping regions (keep longest)
#--------------------------
echo ""
echo "Step 2: Merging overlapping regions (any genus)..."

# Find overlapping regions and keep track of all names
bedtools merge -i "$TEMP_DIR/initial.bed" -c 4 -o collapse > "$TEMP_DIR/overlap_groups.txt"

# For each group of overlapping regions, keep the longest
awk -F'\t' '{
    split($4, names, ",");
    
    # If only one region, output it
    if (length(names) == 1) {
        split(names[1], parts, "|");
        region_name = parts[1];
        genus = parts[2];
        
        split(region_name, coords_parts, ":");
        chrom = coords_parts[1];
        split(coords_parts[2], pos, "-");
        start = pos[1];
        end = pos[2];
        
        print chrom"\t"start"\t"end"\t"region_name"|"genus"\t0\t+";
    } else {
        # Multiple overlapping regions - find the longest
        max_length = 0;
        longest_name = "";
        longest_genus = "";
        
        for (i in names) {
            split(names[i], parts, "|");
            region_name = parts[1];
            genus = parts[2];
            
            split(region_name, coords_parts, ":");
            split(coords_parts[2], pos, "-");
            length_val = pos[2] - pos[1];
            
            if (length_val > max_length) {
                max_length = length_val;
                longest_name = region_name;
                longest_genus = genus;
            }
        }
        
        # Output the longest region
        split(longest_name, coords_parts, ":");
        chrom = coords_parts[1];
        split(coords_parts[2], pos, "-");
        start = pos[1];
        end = pos[2];
        
        print chrom"\t"start"\t"end"\t"longest_name"|"longest_genus"\t0\t+";
    }
}' "$TEMP_DIR/overlap_groups.txt" | bedtools sort > "$TEMP_DIR/no_overlaps.bed"

no_overlap_count=$(wc -l < "$TEMP_DIR/no_overlaps.bed")
removed_overlaps=$((initial_count - no_overlap_count))

echo "  Original regions: $initial_count"
echo "  After removing overlaps: $no_overlap_count"
echo "  >>> REMOVED $removed_overlaps overlapping regions (kept longest) <<<"

#--------------------------
# Step 3: Merge nearby regions within same genus (CREATE MERGED SPANS)
#--------------------------
echo ""
echo "Step 3: Merging nearby regions (<30bp apart) within same genus..."

# Extract unique genera
genus_list=$(awk -F'\t' '{split($4, parts, "|"); print parts[2]}' "$TEMP_DIR/no_overlaps.bed" | sort -u)
genus_count=$(echo "$genus_list" | wc -l)

echo "Found $genus_count unique genera"
echo ""

# Initialize output file
> "$TEMP_DIR/final_merged.bed"

total_proximity_merges=0
skipped_genera=0

# Process each genus separately
current=0
while IFS= read -r genus; do
    current=$((current + 1))
    echo "=== Processing genus $current/$genus_count: $genus ==="
    
    # Extract regions for this genus
    awk -F'\t' -v gn="$genus" '{
        split($4, parts, "|");
        if (parts[2] == gn) print $0;
    }' "$TEMP_DIR/no_overlaps.bed" > "$TEMP_DIR/genus_${current}.bed"
    
    element_count=$(wc -l < "$TEMP_DIR/genus_${current}.bed")
    
    # Check if this is Unclassified or Unknown
    if [[ "$genus" == "Unclassified" || "$genus" == "Unknown" ]]; then
        echo "  Elements: $element_count"
        echo "  >>> SKIPPING proximity merge (Unclassified/Unknown genus) <<<"
        skipped_genera=$((skipped_genera + 1))
        
        # Just copy as-is
        cat "$TEMP_DIR/genus_${current}.bed" >> "$TEMP_DIR/final_merged.bed"
    else
        if [ -s "$TEMP_DIR/genus_${current}.bed" ]; then
            # Merge regions within 30bp for this genus
            # -d 30 means merge if within 30bp
            bedtools merge -d 30 -i "$TEMP_DIR/genus_${current}.bed" -c 4 -o collapse > "$TEMP_DIR/genus_${current}_proximity_groups.txt"
            
            # Process each proximity group
            awk -F'\t' -v genus="$genus" '{
                split($4, names, ",");
                
                if (length(names) == 1) {
                    # Single region - keep as-is
                    split(names[1], parts, "|");
                    region_name = parts[1];
                    
                    split(region_name, coords_parts, ":");
                    chrom = coords_parts[1];
                    split(coords_parts[2], pos, "-");
                    start = pos[1];
                    end = pos[2];
                    
                    print chrom"\t"start"\t"end"\t"region_name"|"genus"\t0\t+";
                } else {
                    # Multiple nearby regions - CREATE MERGED SPAN
                    # Use the merged coordinates from bedtools merge ($1, $2, $3)
                    merged_name = $1":"$2"-"$3;
                    print $1"\t"$2"\t"$3"\t"merged_name"|"genus"\t0\t+";
                }
            }' "$TEMP_DIR/genus_${current}_proximity_groups.txt" >> "$TEMP_DIR/final_merged.bed"
            
            merged_count=$(wc -l < "$TEMP_DIR/genus_${current}_proximity_groups.txt")
            
            echo "  Elements: $element_count"
            echo "  After proximity merge: $merged_count"
            
            if [ $merged_count -lt $element_count ]; then
                merges=$((element_count - merged_count))
                total_proximity_merges=$((total_proximity_merges + merges))
                echo "  >>> MERGED $merges nearby regions into spans <<<"
                
                # Show merge details
                echo "  Merge details:"
                awk -F'\t' '{
                    split($4, names, ",");
                    if (length(names) > 1) {
                        print "    Merged span: "$1":"$2"-"$3;
                        for (i in names) {
                            split(names[i], parts, "|");
                            print "      <- " parts[1];
                        }
                    }
                }' "$TEMP_DIR/genus_${current}_proximity_groups.txt"
            else
                echo "  No proximity merging needed"
            fi
        fi
    fi
    echo ""
done <<< "$genus_list"

#--------------------------
# Step 4: Clean up and prepare final output
#--------------------------
echo "=================================="
echo "MERGING SUMMARY"
echo "=================================="
echo "Removed overlapping regions: $removed_overlaps"
echo "Proximity merges (same genus <30bp): $total_proximity_merges"
echo "Genera skipped from proximity merge: $skipped_genera"
echo ""

# Sort and remove genus from name for final output
bedtools sort -i "$TEMP_DIR/final_merged.bed" | \
awk -F'\t' '{
    split($4, parts, "|");
    region_name = parts[1];
    
    # Extract coordinates to create proper BED format
    split(region_name, coords_parts, ":");
    chrom = coords_parts[1];
    split(coords_parts[2], pos, "-");
    start = pos[1];
    end = pos[2];
    
    print chrom"\t"start"\t"end"\t"region_name"\t0\t+";
}' > "$MERGED_BED"

# Verify output
if [ ! -s "$MERGED_BED" ]; then
    echo "Error: No valid lines in merged BED file after processing."
    exit 1
fi

final_count=$(wc -l < "$MERGED_BED")
echo "Final merged regions: $final_count"
echo ""
echo "First 5 lines of merged BED file:"
head -n 5 "$MERGED_BED"

#--------------------------
# Step 5: Extract sequences
#--------------------------
echo ""
echo "Step 5: Extracting sequences from merged regions..."

bedtools getfasta -fi "$GENOME_FASTA" -bed "$MERGED_BED" -fo "$OUTPUT_FASTA"

# Check if extraction was successful
if [ $? -eq 0 ]; then
    echo "=================================="
    echo "Process completed successfully!"
    echo "=================================="
    echo "Output files:"
    echo "1. Merged BED file: $MERGED_BED"
    echo "2. FASTA sequences: $OUTPUT_FASTA"
    echo ""
    echo "Statistics:"
    echo "  Input regions: $initial_count"
    echo "  After overlap removal: $no_overlap_count"
    echo "  After proximity merge: $final_count"
    echo "  Total regions removed: $((initial_count - final_count))"
    
    # Clean up temporary directory
    rm -rf "$TEMP_DIR"
else
    echo "Error: Failed to extract sequences."
    exit 1
fi