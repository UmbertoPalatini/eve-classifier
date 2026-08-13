import pandas as pd
import re
import csv
import argparse
import sys

class GetTaxonomy:
    """
    Merge the blastx results with taxonomy information, creating a taxonomy signature.
    Also compare with BED file to identify sequences without blast hits.
    
    Keyword arguments:
    blast_file: raw blastx output file
    tax_file: table with taxonomy and other metadata
    bed_file: BED format file with sequence coordinates
    """
    def __init__(self, blast_file: str, tax_file: str, bed_file: str = None) -> object:
        self.blast_file = blast_file
        self.tax_file = tax_file
        self.bed_file = bed_file
        self.missing_ids = []
        self.hit_count = 0
        self.no_hit_count = 0
        self.get_taxonomy()
    
    def get_taxonomy(self) -> None:
        # Define column names for blastx output.
        # Order must match BLAST+ '-outfmt 6' defaults exactly:
        #   qseqid sseqid pident length mismatch gapopen
        #   qstart qend sstart send evalue bitscore
        blast_columns = [
            "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
            "qstart", "qend", "sstart", "send", "evalue", "bitscore"
        ]
        
        # Read the blastx file with specified column names
        df_blast_file = pd.read_csv(self.blast_file, sep="\t", header=None, names=blast_columns)
        
        # Get count of sequences with blast hits
        self.hit_count = len(df_blast_file["qseqid"].unique())
        
        # Read the taxonomy file
        df_tax_file = pd.read_csv(self.tax_file)
        
        # Ensure the column name matches for merging
        if "Accession" in df_tax_file.columns and "sseqid" not in df_tax_file.columns:
            df_tax_file.rename(columns={"Accession": "sseqid"}, inplace=True)
        
        # Merge the blast results with the taxonomy information
        df_merged = pd.merge(df_blast_file, df_tax_file, on="sseqid", how="left")
        
        # If BED file is provided, process it to identify missing hits
        if self.bed_file:
            # Read BED file
            bed_columns = ["chrom", "start", "end", "id", "score", "strand"]
            df_bed = pd.read_csv(self.bed_file, sep="\t", header=None, names=bed_columns)
            
            # Get unique query IDs from blast results
            blast_query_ids = df_blast_file["qseqid"].unique()
            
            # Find IDs in BED file that don't have blast hits
            missing_hits = df_bed[~df_bed["id"].isin(blast_query_ids)]
            
            # Store missing IDs for logging
            self.missing_ids = missing_hits["id"].tolist()
            self.no_hit_count = len(self.missing_ids)
            
            # Write missing IDs to a log file
            with open(f"{self.blast_file}.log", 'w') as log_file:
                log_file.write(f"BLAST Hit Statistics:\n")
                log_file.write(f"Sequences with BLAST hits: {self.hit_count}\n")
                log_file.write(f"Sequences without BLAST hits: {self.no_hit_count}\n")
                log_file.write(f"\nIDs without BLAST hits:\n")
                for missing_id in self.missing_ids:
                    log_file.write(f"{missing_id}\n")
        
        # Save the merged results as TSV (only sequences with BLAST hits)
        df_merged.to_csv(f"{self.blast_file}.tax.tsv", sep='\t', index=False, header=True)

def main():
    # Set up argument parser
    parser = argparse.ArgumentParser(description='Process blastx results and taxonomy data.')
    parser.add_argument('-b', '--blast', required=True, help='Path to the blastx output file')
    parser.add_argument('-t', '--taxonomy', required=True, help='Path to the taxonomy data file')
    parser.add_argument('-bed', '--bed_file', required=False, help='Path to the BED file for comparison')
    
    # Parse arguments
    args = parser.parse_args()
    
    # Display usage information
    if len(sys.argv) == 1 or (len(sys.argv) == 2 and sys.argv[1] in ['-h', '--help']):
        print("==================================")
        print("Viral Taxonomy Assignment Tool")
        print("==================================")
        print("This script processes BLASTX results to add taxonomy information by:")
        print("  1. Merging BLASTX output with taxonomy metadata")
        print("  2. Optionally comparing with BED file to identify sequences without hits")
        print("  3. Creating a comprehensive taxonomy signature table")
        print()
        print("Usage: python get_taxonomy.py -b <blastx_file> -t <taxonomy_file> [-bed <bed_file>]")
        print("Options:")
        print("  -b, --blast      BLASTX output file (required)")
        print("  -t, --taxonomy   Taxonomy metadata file (required)")
        print("  -bed, --bed_file BED file with sequence coordinates (optional)")
        print("  -h, --help       Display this help message")
        print()
        print("Output files created:")
        print("  * <blastx_file>.tax.tsv - TSV file with merged taxonomy information")
        print("  * <blastx_file>.log - Log file with stats and list of sequences without BLAST hits")
        print()
        print("Note: The taxonomy file should contain a column named 'Accession' or 'sseqid'")
        print("      that matches the subject sequence IDs in the BLASTX results.")
        parser.print_help()
        sys.exit(1)
    
    # Process blast results with taxonomy
    print(f"Processing blastx output file: {args.blast}")
    print(f"Using taxonomy data file: {args.taxonomy}")
    if args.bed_file:
        print(f"Using BED file for comparison: {args.bed_file}")
    
    # Merge blast results with taxonomy
    taxonomy = GetTaxonomy(
        blast_file=args.blast,
        tax_file=args.taxonomy,
        bed_file=args.bed_file
    )
    print(f"Created taxonomy file: {args.blast}.tax.tsv")
    
    # Print hit statistics
    if args.bed_file:
        print(f"BLAST Hit Statistics:")
        print(f"Sequences with BLAST hits: {taxonomy.hit_count}")
        print(f"Sequences without BLAST hits: {taxonomy.no_hit_count}")
        print(f"Missing IDs written to: {args.blast}.log")
    
    print("Processing complete!")

if __name__ == "__main__":
    main()