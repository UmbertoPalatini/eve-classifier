#!/usr/bin/env python3
"""
Extract genes and exons from a GFF3 file
"""

import sys
import argparse

def extract_features(gff_file, output_genes, output_exons):
    """
    Extract gene and exon features from GFF file
    
    Args:
        gff_file: Input GFF file path
        output_genes: Output file for genes (or None for stdout)
        output_exons: Output file for exons (or None for stdout)
    """
    genes = []
    exons = []
    
    # Read the GFF file
    with open(gff_file, 'r') as f:
        for line in f:
            # Skip comment lines and empty lines
            if line.startswith('#') or line.strip() == '':
                continue
            
            # Split by tab
            fields = line.strip().split('\t')
            
            if len(fields) < 9:
                continue
            
            # Column 3 is the feature type (0-indexed: column 2)
            feature_type = fields[2]
            
            if feature_type == 'gene':
                genes.append(line)
            elif feature_type == 'exon':
                exons.append(line)
    
    # Write genes
    if output_genes:
        with open(output_genes, 'w') as f:
            f.writelines(genes)
        print(f"Extracted {len(genes)} genes to {output_genes}")
    else:
        print("=== GENES ===")
        for gene in genes:
            print(gene, end='')
        print()
    
    # Write exons
    if output_exons:
        with open(output_exons, 'w') as f:
            f.writelines(exons)
        print(f"Extracted {len(exons)} exons to {output_exons}")
    else:
        print("\n=== EXONS ===")
        for exon in exons:
            print(exon, end='')

def main():
    parser = argparse.ArgumentParser(
        description='Extract genes and exons from GFF3 file',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Extract to separate files
  python extract_gff.py input.gff --genes genes.gff --exons exons.gff
  
  # Print to stdout
  python extract_gff.py input.gff
  
  # Extract only genes
  python extract_gff.py input.gff --genes genes.gff
        """
    )
    
    parser.add_argument('gff_file', help='Input GFF3 file')
    parser.add_argument('--genes', '-g', help='Output file for genes')
    parser.add_argument('--exons', '-e', help='Output file for exons')
    
    args = parser.parse_args()
    
    # Check if input file exists
    try:
        with open(args.gff_file, 'r') as f:
            pass
    except FileNotFoundError:
        print(f"Error: File '{args.gff_file}' not found", file=sys.stderr)
        sys.exit(1)
    
    # Extract features
    extract_features(args.gff_file, args.genes, args.exons)

if __name__ == '__main__':
    main()