#!/usr/bin/env python3

import argparse
import pandas as pd
import subprocess
import os
import re
import tempfile
from pathlib import Path
from datetime import datetime

def extract_prefix_from_filename(input_file):
    """
    Extract prefix from input filename
    Example: "Malaya_185.EEs.tax.sorted.merged_viral_blastx.out.tax.tsv" -> "Malaya_185.EEs.tax"
    """
    basename = os.path.basename(input_file)
    
    # Remove .sorted.merged_viral_blastx.out.tax.tsv if present
    if ".sorted.merged_viral_blastx.out.tax.tsv" in basename:
        prefix = basename.split(".sorted.merged_viral_blastx.out.tax.tsv")[0]
    # Otherwise just remove .tsv extension
    elif basename.endswith(".tsv"):
        prefix = basename[:-4]
    else:
        prefix = basename.split('.')[0] if '.' in basename else basename
    
    return prefix

def create_bed_from_table(input_file, output_bed):
    """
    Convert input table to BED format
    Parse qseqid column that contains coordinates in format: NC_080570.1:9964056-9965987
    Returns the original dataframe for later merging
    """
    # Read the input table
    df = pd.read_csv(input_file, sep='\t')
    
    # Ensure qseqid column exists
    if 'qseqid' not in df.columns:
        raise ValueError("Required column 'qseqid' not found in input file")
    
    # Create lists to hold BED data
    chromosomes = []
    starts = []
    ends = []
    names = []
    integration_lengths = []
    
    # Parse coordinates from qseqid
    pattern = re.compile(r'(.*):(\d+)-(\d+)')
    
    for idx, row in df.iterrows():
        qseqid = row['qseqid']
        match = pattern.match(qseqid)
        
        if match:
            chrom = match.group(1)
            start = int(match.group(2))
            end = int(match.group(3))
            name = qseqid  # Using the full qseqid as the name
            
            # Calculate integration length
            integration_lengths.append(end - start + 1)
            
            # BED format uses 0-based start coordinates
            start = start - 1
            
            chromosomes.append(chrom)
            starts.append(start)
            ends.append(end)
            names.append(name)
        else:
            print(f"Warning: Could not parse coordinates from qseqid: {qseqid}")
    
    # Add integration length to original dataframe
    df['integration_length'] = integration_lengths
    
    # Create a new DataFrame for BED data
    bed_df = pd.DataFrame({
        'chrom': chromosomes,
        'start': starts,
        'end': ends,
        'name': names
    })
    
    # Write to BED file
    bed_df.to_csv(output_bed, sep='\t', header=False, index=False)
    
    return df  # Return original dataframe for later use

def intersect_with_gff(bed_file, gff_file, output_file):
    """
    Intersect BED file with GFF file using bedtools
    """
    cmd = f"bedtools intersect -a {bed_file} -b {gff_file} -wa -wb -loj > {output_file}"
    subprocess.run(cmd, shell=True, check=True)

def intersect_with_bed(bed_file, te_bed_file, output_file):
    """
    Intersect BED file with TE BED file using bedtools
    """
    cmd = f"bedtools intersect -a {bed_file} -b {te_bed_file} -wa -wb -loj > {output_file}"
    subprocess.run(cmd, shell=True, check=True)

def calculate_overlap_percentage(start1, end1, start2, end2):
    """
    Calculate the percentage of region1 that overlaps with region2
    """
    # Calculate overlap
    overlap_start = max(start1, start2)
    overlap_end = min(end1, end2)
    
    if overlap_start >= overlap_end:
        return 0.0
    
    overlap_length = overlap_end - overlap_start
    region1_length = end1 - start1
    
    if region1_length == 0:
        return 0.0
    
    return (overlap_length / region1_length) * 100

def process_intersections(bed_file, intersection_file, original_df, feature_type):
    """
    Process intersection results and calculate overlap percentages
    Returns a dataframe with original data plus overlap information
    """
    # Read the intersection file
    # BED columns (4) + GFF columns (9) = 13 columns total
    bed_cols = ['chrom', 'start', 'end', 'name']
    gff_cols = ['gff_chrom', 'gff_source', 'gff_type', 'gff_start', 'gff_end', 
                'gff_score', 'gff_strand', 'gff_phase', 'gff_attributes']
    
    all_cols = bed_cols + gff_cols
    
    # Read intersection results
    if os.path.getsize(intersection_file) > 0:
        intersect_df = pd.read_csv(intersection_file, sep='\t', header=None, names=all_cols)
    else:
        return None
    
    # Parse gene IDs and products from GFF attributes if present
    gene_ids = []
    gene_products = []
    overlap_percentages = []
    
    for idx, row in intersect_df.iterrows():
        # Extract gene ID from attributes
        gene_id = "."
        gene_product = "."
        if pd.notna(row['gff_attributes']) and row['gff_attributes'] != '.':
            attributes = row['gff_attributes']
            # Try to extract ID or gene_id
            if 'ID=' in attributes:
                gene_id = attributes.split('ID=')[1].split(';')[0]
            elif 'gene_id=' in attributes:
                gene_id = attributes.split('gene_id=')[1].split(';')[0]
            elif 'Parent=' in attributes:
                gene_id = attributes.split('Parent=')[1].split(';')[0]
            
            # Try to extract product information
            if 'product=' in attributes:
                gene_product = attributes.split('product=')[1].split(';')[0]
                # URL decode if needed (replace %20 with space, etc.)
                gene_product = gene_product.replace('%20', ' ').replace('%2C', ',')
            elif 'Product=' in attributes:
                gene_product = attributes.split('Product=')[1].split(';')[0]
                gene_product = gene_product.replace('%20', ' ').replace('%2C', ',')
            elif 'description=' in attributes:
                gene_product = attributes.split('description=')[1].split(';')[0]
                gene_product = gene_product.replace('%20', ' ').replace('%2C', ',')
            elif 'Description=' in attributes:
                gene_product = attributes.split('Description=')[1].split(';')[0]
                gene_product = gene_product.replace('%20', ' ').replace('%2C', ',')
            elif 'Name=' in attributes:
                gene_product = attributes.split('Name=')[1].split(';')[0]
                gene_product = gene_product.replace('%20', ' ').replace('%2C', ',')
        
        gene_ids.append(gene_id)
        gene_products.append(gene_product)
        
        # Calculate overlap percentage
        if row['gff_chrom'] != '.' and pd.notna(row['gff_start']):
            # Convert coordinates (BED is 0-based, GFF is 1-based)
            integration_start = row['start'] + 1  # Convert back to 1-based
            integration_end = row['end']
            feature_start = int(row['gff_start'])
            feature_end = int(row['gff_end'])
            
            overlap_pct = calculate_overlap_percentage(
                integration_start, integration_end,
                feature_start, feature_end
            )
            overlap_percentages.append(round(overlap_pct, 2))
        else:
            overlap_percentages.append(0.0)
    
    intersect_df[f'{feature_type}_id'] = gene_ids
    intersect_df[f'{feature_type}_product'] = gene_products
    intersect_df[f'{feature_type}_overlap_pct'] = overlap_percentages
    
    # Group by integration site (name) and aggregate results
    grouped = intersect_df.groupby('name').agg({
        f'{feature_type}_id': lambda x: ';'.join([str(i) for i in x if i != '.']),
        f'{feature_type}_product': lambda x: ';'.join([str(i) for i in x if i != '.']),
        f'{feature_type}_overlap_pct': 'max',  # Take maximum overlap percentage
        'gff_start': lambda x: ';'.join([str(i) for i in x if pd.notna(i) and i != '.']),
        'gff_end': lambda x: ';'.join([str(i) for i in x if pd.notna(i) and i != '.'])
    }).reset_index()
    
    # Rename columns for clarity
    grouped.rename(columns={
        'name': 'qseqid',
        'gff_start': f'{feature_type}_starts',
        'gff_end': f'{feature_type}_ends'
    }, inplace=True)
    
    # Clean up empty values
    grouped[f'{feature_type}_id'] = grouped[f'{feature_type}_id'].replace('', 'none')
    grouped[f'{feature_type}_product'] = grouped[f'{feature_type}_product'].replace('', 'none')
    grouped[f'{feature_type}_starts'] = grouped[f'{feature_type}_starts'].replace('', 'none')
    grouped[f'{feature_type}_ends'] = grouped[f'{feature_type}_ends'].replace('', 'none')
    
    return grouped

def process_te_intersections(bed_file, intersection_file, original_df):
    """
    Process TE intersection results and calculate overlap percentages
    TE BED format has name in column 4 and class in column 11
    Returns a dataframe with original data plus TE overlap information
    """
    # Read the intersection file
    # Query BED columns (4) + TE BED columns (15) = 19 columns total
    bed_cols = ['chrom', 'start', 'end', 'name']
    te_cols = ['te_chrom', 'te_start', 'te_end', 'te_name', 'te_score', 'te_strand',
               'te_col7', 'te_col8', 'te_col9', 'te_col10', 'te_class', 
               'te_col12', 'te_col13', 'te_col14', 'te_col15']
    
    all_cols = bed_cols + te_cols
    
    # Read intersection results
    if os.path.getsize(intersection_file) > 0:
        intersect_df = pd.read_csv(intersection_file, sep='\t', header=None, names=all_cols)
    else:
        return None
    
    # Process TE overlaps
    te_names = []
    te_classes = []
    overlap_percentages = []
    
    for idx, row in intersect_df.iterrows():
        # Get TE name and class
        te_name = "."
        te_class = "."
        
        if pd.notna(row['te_name']) and row['te_name'] != '.':
            te_name = row['te_name']
        
        if pd.notna(row['te_class']) and row['te_class'] != '.':
            te_class = row['te_class']
        
        te_names.append(te_name)
        te_classes.append(te_class)
        
        # Calculate overlap percentage
        if row['te_chrom'] != '.' and pd.notna(row['te_start']):
            # Both are BED format (0-based)
            integration_start = row['start']
            integration_end = row['end']
            te_start = int(row['te_start'])
            te_end = int(row['te_end'])
            
            overlap_pct = calculate_overlap_percentage(
                integration_start, integration_end,
                te_start, te_end
            )
            overlap_percentages.append(round(overlap_pct, 2))
        else:
            overlap_percentages.append(0.0)
    
    intersect_df['tes_name'] = te_names
    intersect_df['tes_class'] = te_classes
    intersect_df['tes_overlap_pct'] = overlap_percentages
    
    # Group by integration site (name) and aggregate results
    grouped = intersect_df.groupby('name').agg({
        'tes_name': lambda x: ';'.join([str(i) for i in x if i != '.']),
        'tes_class': lambda x: ';'.join([str(i) for i in x if i != '.']),
        'tes_overlap_pct': 'max',  # Take maximum overlap percentage
        'te_start': lambda x: ';'.join([str(int(i)) for i in x if pd.notna(i) and i != '.']),
        'te_end': lambda x: ';'.join([str(int(i)) for i in x if pd.notna(i) and i != '.'])
    }).reset_index()
    
    # Rename columns for clarity
    grouped.rename(columns={
        'name': 'qseqid',
        'te_start': 'tes_starts',
        'te_end': 'tes_ends'
    }, inplace=True)
    
    # Clean up empty values
    grouped['tes_name'] = grouped['tes_name'].replace('', 'none')
    grouped['tes_class'] = grouped['tes_class'].replace('', 'none')
    grouped['tes_starts'] = grouped['tes_starts'].replace('', 'none')
    grouped['tes_ends'] = grouped['tes_ends'].replace('', 'none')
    
    return grouped

def merge_results(original_df, genes_results, exons_results, tes_results):
    """
    Merge all results into a final output table
    """
    # Start with original dataframe
    final_df = original_df.copy()
    
    # Merge gene results if available
    if genes_results is not None:
        final_df = final_df.merge(
            genes_results[['qseqid', 'genes_id', 'genes_product', 'genes_overlap_pct', 'genes_starts', 'genes_ends']], 
            on='qseqid', 
            how='left'
        )
    else:
        final_df['genes_id'] = 'none'
        final_df['genes_product'] = 'none'
        final_df['genes_overlap_pct'] = 0.0
        final_df['genes_starts'] = 'none'
        final_df['genes_ends'] = 'none'
    
    # Merge exon results if available
    if exons_results is not None:
        final_df = final_df.merge(
            exons_results[['qseqid', 'exons_id', 'exons_product', 'exons_overlap_pct', 'exons_starts', 'exons_ends']], 
            on='qseqid', 
            how='left'
        )
    else:
        final_df['exons_id'] = 'none'
        final_df['exons_product'] = 'none'
        final_df['exons_overlap_pct'] = 0.0
        final_df['exons_starts'] = 'none'
        final_df['exons_ends'] = 'none'
    
    # Merge TE results if available
    if tes_results is not None:
        final_df = final_df.merge(
            tes_results[['qseqid', 'tes_name', 'tes_class', 'tes_overlap_pct', 'tes_starts', 'tes_ends']], 
            on='qseqid', 
            how='left'
        )
    else:
        final_df['tes_name'] = 'none'
        final_df['tes_class'] = 'none'
        final_df['tes_overlap_pct'] = 0.0
        final_df['tes_starts'] = 'none'
        final_df['tes_ends'] = 'none'
    
    # Fill NaN values
    final_df = final_df.fillna({
        'genes_id': 'none',
        'genes_product': 'none',
        'genes_overlap_pct': 0.0,
        'genes_starts': 'none',
        'genes_ends': 'none',
        'exons_id': 'none',
        'exons_product': 'none',
        'exons_overlap_pct': 0.0,
        'exons_starts': 'none',
        'exons_ends': 'none',
        'tes_name': 'none',
        'tes_class': 'none',
        'tes_overlap_pct': 0.0,
        'tes_starts': 'none',
        'tes_ends': 'none'
    })
    
    # Add a column indicating if integration is in gene/exon/intron/TE
    location_types = []
    for idx, row in final_df.iterrows():
        if row['exons_id'] != 'none':
            location_types.append('exonic')
        elif row['genes_id'] != 'none':
            location_types.append('intronic')
        else:
            location_types.append('intergenic')
    
    final_df['location_type'] = location_types
    
    # Reorder columns for better readability
    cols_order = ['qseqid'] + [col for col in original_df.columns if col != 'qseqid'] + [
        'location_type', 
        'genes_id', 'genes_product', 'genes_overlap_pct', 'genes_starts', 'genes_ends',
        'exons_id', 'exons_product', 'exons_overlap_pct', 'exons_starts', 'exons_ends',
        'tes_name', 'tes_class', 'tes_overlap_pct', 'tes_starts', 'tes_ends'
    ]
    
    # Only include columns that exist
    cols_order = [col for col in cols_order if col in final_df.columns]
    final_df = final_df[cols_order]
    
    return final_df

def write_log_file(log_file, input_file, genes_gff, exons_gff, te_bed, final_df):
    """
    Write comprehensive log file with analysis statistics
    """
    with open(log_file, 'w') as f:
        # Header
        f.write("="*80 + "\n")
        f.write("VIRAL INTEGRATION ANALYSIS LOG\n")
        f.write("="*80 + "\n\n")
        
        # Analysis details
        f.write("Analysis Date: {}\n".format(datetime.now().strftime("%Y-%m-%d %H:%M:%S")))
        f.write("Input File: {}\n".format(input_file))
        f.write("Genes GFF: {}\n".format(genes_gff))
        f.write("Exons GFF: {}\n".format(exons_gff))
        f.write("TEs BED: {}\n\n".format(te_bed if te_bed else "Not provided"))
        
        # Basic statistics
        f.write("-"*80 + "\n")
        f.write("GENERAL STATISTICS\n")
        f.write("-"*80 + "\n")
        f.write("Total number of putative EVEs (Endogenous Viral Elements): {}\n".format(len(final_df)))
        
        if 'integration_length' in final_df.columns:
            f.write("Average integration length: {:.1f} bp\n".format(final_df['integration_length'].mean()))
            f.write("Median integration length: {:.1f} bp\n".format(final_df['integration_length'].median()))
            f.write("Min integration length: {} bp\n".format(final_df['integration_length'].min()))
            f.write("Max integration length: {} bp\n\n".format(final_df['integration_length'].max()))
        
        # Viral family statistics using Family column
        f.write("-"*80 + "\n")
        f.write("VIRAL FAMILY DISTRIBUTION\n")
        f.write("-"*80 + "\n")
        
        if 'Family' in final_df.columns:
            family_counts = final_df['Family'].value_counts()
            f.write("Number of unique viral families: {}\n\n".format(len(family_counts)))
            f.write("Distribution by viral family:\n")
            for family, count in family_counts.items():
                percentage = (count / len(final_df)) * 100
                f.write("  {}: {} ({:.1f}%)\n".format(family, count, percentage))
            f.write("\n")
            
            # Also show species distribution for each family
            f.write("Species distribution by family:\n")
            for family in family_counts.index[:5]:  # Top 5 families
                family_data = final_df[final_df['Family'] == family]
                if 'Species' in final_df.columns:
                    species_counts = family_data['Species'].value_counts()
                    f.write("\n  {}:\n".format(family))
                    for species, count in species_counts.items():
                        f.write("    - {}: {}\n".format(species, count))
            f.write("\n")
        else:
            f.write("No 'Family' column found in the data\n\n")
        
        # Genomic location statistics
        f.write("-"*80 + "\n")
        f.write("GENOMIC LOCATION DISTRIBUTION\n")
        f.write("-"*80 + "\n")
        
        location_counts = final_df['location_type'].value_counts()
        for location, count in location_counts.items():
            percentage = (count / len(final_df)) * 100
            f.write("{}: {} ({:.1f}%)\n".format(location.capitalize(), count, percentage))
        f.write("\n")
        
        # Gene overlap statistics
        f.write("-"*80 + "\n")
        f.write("GENE OVERLAP STATISTICS\n")
        f.write("-"*80 + "\n")
        
        genes_with_overlap = final_df[final_df['genes_overlap_pct'] > 0]
        if len(genes_with_overlap) > 0:
            f.write("EVEs overlapping with genes: {} ({:.1f}%)\n".format(
                len(genes_with_overlap), (len(genes_with_overlap) / len(final_df)) * 100))
            f.write("Average gene overlap: {:.2f}%\n".format(genes_with_overlap['genes_overlap_pct'].mean()))
            f.write("Median gene overlap: {:.2f}%\n".format(genes_with_overlap['genes_overlap_pct'].median()))
            f.write("Maximum gene overlap: {:.2f}%\n\n".format(genes_with_overlap['genes_overlap_pct'].max()))
            
            # Overlap distribution
            f.write("Gene overlap distribution:\n")
            overlap_ranges = [(0, 25), (25, 50), (50, 75), (75, 100)]
            for start, end in overlap_ranges:
                if end == 100:
                    count = len(genes_with_overlap[(genes_with_overlap['genes_overlap_pct'] > start) & 
                                                  (genes_with_overlap['genes_overlap_pct'] <= end)])
                else:
                    count = len(genes_with_overlap[(genes_with_overlap['genes_overlap_pct'] > start) & 
                                                  (genes_with_overlap['genes_overlap_pct'] <= end)])
                if count > 0:
                    f.write("  {}%-{}%: {} EVEs\n".format(start, end, count))
            
            # List unique genes with integrations
            unique_genes = set()
            unique_products = []
            for idx, row in genes_with_overlap.iterrows():
                if row['genes_id'] != 'none':
                    gene_ids = row['genes_id'].split(';')
                    gene_prods = row['genes_product'].split(';') if 'genes_product' in row and row['genes_product'] != 'none' else []
                    for i, gene_id in enumerate(gene_ids):
                        if gene_id not in unique_genes:
                            unique_genes.add(gene_id)
                            if i < len(gene_prods) and gene_prods[i] != 'none':
                                unique_products.append(f"{gene_id}: {gene_prods[i]}")
                            else:
                                unique_products.append(gene_id)
            
            f.write("\nNumber of unique genes with integrations: {}\n".format(len(unique_genes)))
            if unique_products and len(unique_products) <= 20:  # Show products if not too many
                f.write("\nGene products with integrations:\n")
                for prod in sorted(unique_products)[:20]:
                    f.write("  - {}\n".format(prod))
        else:
            f.write("No EVEs overlapping with genes\n")
        f.write("\n")
        
        # Exon overlap statistics
        f.write("-"*80 + "\n")
        f.write("EXON OVERLAP STATISTICS\n")
        f.write("-"*80 + "\n")
        
        exons_with_overlap = final_df[final_df['exons_overlap_pct'] > 0]
        if len(exons_with_overlap) > 0:
            f.write("EVEs overlapping with exons: {} ({:.1f}%)\n".format(
                len(exons_with_overlap), (len(exons_with_overlap) / len(final_df)) * 100))
            f.write("Average exon overlap: {:.2f}%\n".format(exons_with_overlap['exons_overlap_pct'].mean()))
            f.write("Median exon overlap: {:.2f}%\n".format(exons_with_overlap['exons_overlap_pct'].median()))
            f.write("Maximum exon overlap: {:.2f}%\n\n".format(exons_with_overlap['exons_overlap_pct'].max()))
            
            # Overlap distribution
            f.write("Exon overlap distribution:\n")
            for start, end in overlap_ranges:
                if end == 100:
                    count = len(exons_with_overlap[(exons_with_overlap['exons_overlap_pct'] > start) & 
                                                   (exons_with_overlap['exons_overlap_pct'] <= end)])
                else:
                    count = len(exons_with_overlap[(exons_with_overlap['exons_overlap_pct'] > start) & 
                                                   (exons_with_overlap['exons_overlap_pct'] <= end)])
                if count > 0:
                    f.write("  {}%-{}%: {} EVEs\n".format(start, end, count))
        else:
            f.write("No EVEs overlapping with exons\n")
        f.write("\n")
        
        # TE overlap statistics
        if te_bed:
            f.write("-"*80 + "\n")
            f.write("TRANSPOSABLE ELEMENT (TE) OVERLAP STATISTICS\n")
            f.write("-"*80 + "\n")
            
            tes_with_overlap = final_df[final_df['tes_overlap_pct'] > 0]
            if len(tes_with_overlap) > 0:
                f.write("EVEs overlapping with TEs: {} ({:.1f}%)\n".format(
                    len(tes_with_overlap), (len(tes_with_overlap) / len(final_df)) * 100))
                f.write("Average TE overlap: {:.2f}%\n".format(tes_with_overlap['tes_overlap_pct'].mean()))
                f.write("Median TE overlap: {:.2f}%\n".format(tes_with_overlap['tes_overlap_pct'].median()))
                f.write("Maximum TE overlap: {:.2f}%\n\n".format(tes_with_overlap['tes_overlap_pct'].max()))
                
                # Overlap distribution
                f.write("TE overlap distribution:\n")
                for start, end in overlap_ranges:
                    if end == 100:
                        count = len(tes_with_overlap[(tes_with_overlap['tes_overlap_pct'] > start) & 
                                                     (tes_with_overlap['tes_overlap_pct'] <= end)])
                    else:
                        count = len(tes_with_overlap[(tes_with_overlap['tes_overlap_pct'] > start) & 
                                                     (tes_with_overlap['tes_overlap_pct'] <= end)])
                    if count > 0:
                        f.write("  {}%-{}%: {} EVEs\n".format(start, end, count))
                
                # TE class distribution
                f.write("\nTE class distribution for overlapping EVEs:\n")
                te_classes_all = []
                for idx, row in tes_with_overlap.iterrows():
                    if row['tes_class'] != 'none':
                        classes = row['tes_class'].split(';')
                        te_classes_all.extend(classes)
                
                if te_classes_all:
                    te_class_counts = pd.Series(te_classes_all).value_counts()
                    for te_class, count in te_class_counts.items():
                        percentage = (count / len(te_classes_all)) * 100
                        f.write("  {}: {} ({:.1f}%)\n".format(te_class, count, percentage))
                
                # List unique TE families
                unique_tes = set()
                for idx, row in tes_with_overlap.iterrows():
                    if row['tes_name'] != 'none':
                        te_names = row['tes_name'].split(';')
                        unique_tes.update(te_names)
                
                f.write("\nNumber of unique TEs overlapping with EVEs: {}\n".format(len(unique_tes)))
            else:
                f.write("No EVEs overlapping with TEs\n")
            f.write("\n")
        
        # Additional viral information statistics
        f.write("-"*80 + "\n")
        f.write("VIRAL HOST AND PROTEIN INFORMATION\n")
        f.write("-"*80 + "\n")
        
        if 'Host' in final_df.columns:
            host_counts = final_df['Host'].value_counts()
            f.write("Number of unique viral hosts: {}\n\n".format(len(host_counts)))
            f.write("Top 10 viral hosts:\n")
            for host, count in host_counts.head(10).items():
                percentage = (count / len(final_df)) * 100
                f.write("  {}: {} ({:.1f}%)\n".format(host, count, percentage))
            f.write("\n")
        
        if 'Protein' in final_df.columns:
            protein_counts = final_df['Protein'].value_counts()
            f.write("Number of unique viral proteins: {}\n\n".format(len(protein_counts)))
            f.write("Top viral proteins:\n")
            for protein, count in protein_counts.head(10).items():
                percentage = (count / len(final_df)) * 100
                f.write("  {}: {} ({:.1f}%)\n".format(protein, count, percentage))
            f.write("\n")
        
        if 'Molecule_type' in final_df.columns:
            mol_counts = final_df['Molecule_type'].value_counts()
            f.write("Viral genome types:\n")
            for mol_type, count in mol_counts.items():
                percentage = (count / len(final_df)) * 100
                f.write("  {}: {} ({:.1f}%)\n".format(mol_type, count, percentage))
            f.write("\n")
        
        # Chromosome distribution
        f.write("-"*80 + "\n")
        f.write("CHROMOSOME/SCAFFOLD DISTRIBUTION\n")
        f.write("-"*80 + "\n")
        
        # Extract chromosome from qseqid
        chromosomes = []
        for qseqid in final_df['qseqid']:
            if ':' in qseqid:
                chromosomes.append(qseqid.split(':')[0])
        
        if chromosomes:
            chrom_counts = pd.Series(chromosomes).value_counts()
            f.write("Number of unique chromosomes/scaffolds: {}\n\n".format(len(chrom_counts)))
            
            # Show top 10 chromosomes
            f.write("Top 10 chromosomes/scaffolds by EVE count:\n")
            for chrom, count in chrom_counts.head(10).items():
                percentage = (count / len(chromosomes)) * 100
                f.write("  {}: {} ({:.1f}%)\n".format(chrom, count, percentage))
        f.write("\n")
        
        # Combined analysis by viral family and location
        if 'Family' in final_df.columns:
            f.write("-"*80 + "\n")
            f.write("VIRAL FAMILY BY GENOMIC LOCATION\n")
            f.write("-"*80 + "\n")
            
            crosstab = pd.crosstab(final_df['Family'], final_df['location_type'])
            f.write(crosstab.to_string())
            f.write("\n\n")
            
            # Add percentages for each family
            f.write("\nPercentage distribution by family:\n")
            for family in final_df['Family'].unique():
                family_data = final_df[final_df['Family'] == family]
                total = len(family_data)
                exonic = (family_data['location_type'] == 'exonic').sum()
                intronic = (family_data['location_type'] == 'intronic').sum()
                intergenic = (family_data['location_type'] == 'intergenic').sum()
                f.write("  {}:\n".format(family))
                f.write("    Exonic: {}/{} ({:.1f}%)\n".format(exonic, total, (exonic/total)*100 if total > 0 else 0))
                f.write("    Intronic: {}/{} ({:.1f}%)\n".format(intronic, total, (intronic/total)*100 if total > 0 else 0))
                f.write("    Intergenic: {}/{} ({:.1f}%)\n".format(intergenic, total, (intergenic/total)*100 if total > 0 else 0))
            f.write("\n")
        
        # TE overlap by viral family
        if te_bed and 'Family' in final_df.columns:
            f.write("-"*80 + "\n")
            f.write("TE OVERLAP BY VIRAL FAMILY\n")
            f.write("-"*80 + "\n")
            
            tes_with_overlap = final_df[final_df['tes_overlap_pct'] > 0]
            if len(tes_with_overlap) > 0:
                f.write("Viral families with TE overlaps:\n")
                for family in final_df['Family'].unique():
                    family_data = final_df[final_df['Family'] == family]
                    family_te_overlap = family_data[family_data['tes_overlap_pct'] > 0]
                    total = len(family_data)
                    overlapping = len(family_te_overlap)
                    if overlapping > 0:
                        percentage = (overlapping / total) * 100
                        avg_overlap = family_te_overlap['tes_overlap_pct'].mean()
                        f.write("  {}: {}/{} ({:.1f}%) - avg overlap: {:.1f}%\n".format(
                            family, overlapping, total, percentage, avg_overlap))
                f.write("\n")
        
        # Candidates lying largely inside a gene span.
        # NOTE: this is a descriptive diagnostic only. It is NOT the
        # "high-confidence EVE set" defined downstream (analysis/filter_EVEs.py),
        # which retains candidates with <= T% overlap with TEs or characterized
        # exons. The two criteria run in opposite directions -- do not conflate.
        f.write("-"*80 + "\n")
        f.write("CANDIDATES WITH HIGH GENE OVERLAP (diagnostic)\n")
        f.write("-"*80 + "\n")

        deep_in_gene = final_df[final_df['genes_overlap_pct'] > 75]
        f.write("EVEs with >75% gene overlap: {}\n".format(len(deep_in_gene)))

        if len(deep_in_gene) > 0 and 'Family' in final_df.columns:
            f.write("\nEVEs with >75% gene overlap, by viral family:\n")
            for family, count in deep_in_gene['Family'].value_counts().items():
                f.write("  {}: {}\n".format(family, count))

            # Also show species if available
            if 'Species' in deep_in_gene.columns:
                f.write("\nEVEs with >75% gene overlap, by viral species:\n")
                for species, count in deep_in_gene['Species'].value_counts().head(10).items():
                    f.write("  {}: {}\n".format(species, count))
        
        f.write("\n")
        f.write("="*80 + "\n")
        f.write("END OF LOG\n")
        f.write("="*80 + "\n")

def parse_arguments():
    """Parse command line arguments"""
    parser = argparse.ArgumentParser(
        description="Intersect viral integration sites with genomic features and calculate overlap percentages",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example usage:
    %(prog)s -i Malaya_185.EEs.tax.sorted.merged_viral_blastx.out.tax.tsv -g genes.gff -e exons.gff -t TEs.bed
        
Output:
    - <prefix>.intersect_results.annotated.tsv: Final table with overlap percentages
    - <prefix>.intersect_results.annotated.log: Detailed analysis log file
      (prefix is extracted from input filename)
        """
    )
    
    # Input/output options
    parser.add_argument("-i", "--input", required=True, 
                        help="Input table with viral integration sites (TSV format with 'qseqid' column)")
    
    # GFF files
    parser.add_argument("-g", "--genes_gff", required=True, 
                        help="GFF/GFF3 file with gene annotations")
    parser.add_argument("-e", "--exons_gff", required=True, 
                        help="GFF/GFF3 file with exon annotations")
    
    # TE BED file (optional)
    parser.add_argument("-t", "--te_bed", required=False, default=None,
                        help="BED file with transposable element annotations (optional)")
    
    return parser.parse_args()

def check_dependencies():
    """Check if required tools are installed"""
    try:
        subprocess.run("bedtools --version", shell=True, check=True, 
                      capture_output=True, text=True)
    except subprocess.CalledProcessError:
        print("Error: bedtools is not installed or not in PATH")
        print("Please install bedtools: conda install -c bioconda bedtools")
        return False
    return True

def main():
    # Check dependencies
    if not check_dependencies():
        return 1
    
    # Parse arguments
    args = parse_arguments()
    
    # Extract prefix from input filename
    prefix = extract_prefix_from_filename(args.input)
    print(f"Using prefix: {prefix}")
    
    # Define output files
    output_file = f"{prefix}.intersect_results.annotated.tsv"
    log_file = f"{prefix}.intersect_results.annotated.log"
    
    # Create temporary directory for intermediate files
    with tempfile.TemporaryDirectory() as temp_dir:
        # Step 1: Create BED file from input table (temporary)
        bed_file = os.path.join(temp_dir, "temp.bed")
        original_df = create_bed_from_table(args.input, bed_file)
        
        # Step 2: Intersect with genes GFF (temporary)
        genes_intersection = os.path.join(temp_dir, "genes_intersection.tsv")
        intersect_with_gff(bed_file, args.genes_gff, genes_intersection)
        
        # Step 3: Intersect with exons GFF (temporary)
        exons_intersection = os.path.join(temp_dir, "exons_intersection.tsv")
        intersect_with_gff(bed_file, args.exons_gff, exons_intersection)
        
        # Step 4: Intersect with TEs BED if provided (temporary)
        tes_results = None
        if args.te_bed:
            print("Processing TE intersections...")
            tes_intersection = os.path.join(temp_dir, "tes_intersection.tsv")
            intersect_with_bed(bed_file, args.te_bed, tes_intersection)
            tes_results = process_te_intersections(bed_file, tes_intersection, original_df)
        
        # Step 5: Process intersections and calculate overlap percentages
        print("Processing gene intersections...")
        genes_results = process_intersections(bed_file, genes_intersection, original_df, 'genes')
        
        print("Processing exon intersections...")
        exons_results = process_intersections(bed_file, exons_intersection, original_df, 'exons')
        
        # Step 6: Merge all results
        final_df = merge_results(original_df, genes_results, exons_results, tes_results)
        
        # Save final output
        final_df.to_csv(output_file, sep='\t', index=False)
        print(f"\nCreated annotated results file: {output_file}")
        
        # Write log file
        write_log_file(log_file, args.input, args.genes_gff, args.exons_gff, args.te_bed, final_df)
        print(f"Created log file: {log_file}")
        
        # Print summary to console
        print("\n=== Summary Statistics ===")
        print(f"Total integrations: {len(final_df)}")
        print(f"Exonic integrations: {(final_df['location_type'] == 'exonic').sum()}")
        print(f"Intronic integrations: {(final_df['location_type'] == 'intronic').sum()}")
        print(f"Intergenic integrations: {(final_df['location_type'] == 'intergenic').sum()}")
        
        if len(final_df) > 0:
            genes_with_overlap = final_df[final_df['genes_overlap_pct'] > 0]
            if len(genes_with_overlap) > 0:
                print(f"\nAverage gene overlap: {genes_with_overlap['genes_overlap_pct'].mean():.2f}%")
                print(f"Maximum gene overlap: {genes_with_overlap['genes_overlap_pct'].max():.2f}%")
            
            exons_with_overlap = final_df[final_df['exons_overlap_pct'] > 0]
            if len(exons_with_overlap) > 0:
                print(f"\nAverage exon overlap: {exons_with_overlap['exons_overlap_pct'].mean():.2f}%")
                print(f"Maximum exon overlap: {exons_with_overlap['exons_overlap_pct'].max():.2f}%")
            
            if args.te_bed:
                tes_with_overlap = final_df[final_df['tes_overlap_pct'] > 0]
                if len(tes_with_overlap) > 0:
                    print(f"\nEVEs overlapping with TEs: {len(tes_with_overlap)} ({(len(tes_with_overlap)/len(final_df))*100:.1f}%)")
                    print(f"Average TE overlap: {tes_with_overlap['tes_overlap_pct'].mean():.2f}%")
                    print(f"Maximum TE overlap: {tes_with_overlap['tes_overlap_pct'].max():.2f}%")
    
    print(f"\nDetailed statistics saved to: {log_file}")
    print("All operations completed successfully!")
    
    return 0

if __name__ == "__main__":
    exit(main())