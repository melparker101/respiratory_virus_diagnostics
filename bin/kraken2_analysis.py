#!/usr/bin/env python3

# From Nicholas Sanderson
# Adapted by Melody Parker

#### Libraries ####
import os
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import glob
import sys


#### Functions ####
def load_report_dfs(report_files, report_header, output_csv='reports_combined.csv'):
    """
    Combines the Kraken2 report files into a single DataFrame and writes to csv.
    """
    reports = []
    for report_file in report_files:
        sample_name = '_'.join(os.path.basename(report_file).replace('.txt', '').split('_')[:-2])

        df = pd.read_csv(report_file, sep='\t', names=report_header)
        
        # Debug output (optional - remove in production)
        # print(df.dtypes)
        # print(df['name'].head())
        
        df['name'] = df['name'].str.strip()
        df['sample_name'] = sample_name

        reports.append(df)
        
    # Concatenate all DataFrames into one
    reports_combined = pd.concat(reports, ignore_index=True)
        
    # Move 'sample_name' to the front
    cols = ['sample_name'] + [col for col in reports_combined.columns if col != 'sample_name']
    reports_combined = reports_combined[cols]
    
    # Write to CSV and return variable
    reports_combined.to_csv(output_csv, index=False, header=True)
    return reports_combined

def load_taxid_to_name(df_report):
    """
    Creates a dictionary mapping taxids to names from the Kraken2 report DataFrame.
    """
    taxid_to_name = dict(zip(df_report['taxid'].astype(str).str.strip(), df_report['name'].str.strip()))
    return taxid_to_name

def get_domain_counts(df, output_csv='domains.csv'):
    """
    Filters for specific taxonomic domains and writes reads counts per sample to CSV.
    """
    taxids = [2, 9606, 10239, 0]  # Bacteria, Human, Viral, Unclassified
    df_domains = df[df['taxid'].isin(taxids)]
    df_domains = df_domains[['sample_name', 'name', 'reads']]
    df_pivot = df_domains.pivot_table(index='sample_name', columns='name', values='reads')
    df_pivot.columns = [col.lower().replace(' ', '_') for col in df_pivot.columns]
    df_pivot['total'] = df_pivot.sum(axis=1)
    df_pivot.to_csv(output_csv)
    return df_pivot
            
def get_species_matrix(df_report, output_csv = 'species_matrix.csv'):
    """
    Creates a species matrix from the Kraken2 report DataFrame.
    """
    df = df_report[df_report['taxon'] == 'S']  # Reduce to only species level taxons
    df = df[df['taxid'] != 9606]  # Exclude human reads

    ## Create a pivot table with the species names as the indexes, samples as  
    ## the columns and reads as the values
    df = df[['sample_name', 'name', 'reads']]
    species_mat = df.pivot_table(index='name', columns='sample_name', values='reads')

    ## Add an extra column with the sum of each species then sort by most abundant species
    ## and take the top 30
    species_mat['Total species reads'] = species_mat.sum(axis=1)
    species_mat.rename(columns={'name': 'Name'}, inplace=True)
    species_mat.sort_values(by='Total species reads', inplace=True, ascending=False)
    
    # Plot
    species_mat.to_csv(output_csv)
    return species_mat

# def create_heatmap(species_mat):
#     """
#     Plots the species matrix as a heatmap.
#     """
#     species_mat.drop(['Total species reads'], axis=1, inplace=True)
#     ax1 = sns.heatmap(species_mat)
#     plt.tight_layout()
#     plt.savefig('heatmap.png', dpi=300)
#     plt.clf()

# def create_heatmap(species_mat, outpath="heatmap.png"):
#     df = species_mat.copy()
#     df = df.drop(columns=["Total species reads"], errors="ignore")

#     df.columns = (
#         df.columns
#         .str.replace("AD_winter_study_", "", regex=False)
#         .str.replace("_rpt.*", "", regex=True)
#     )

#     ax1 = sns.heatmap(df)
#     plt.tight_layout()
#     plt.savefig(outpath, dpi=300)
#     plt.clf()

def create_heatmap(species_mat, outpath="heatmap.png"):
    df = species_mat.copy()
    df = df.drop(columns=["Total species reads"], errors="ignore")

    df.columns = (
        df.columns
        .str.replace("AD_winter_study_", "", regex=False)
        .str.replace("_rpt.*", "", regex=True)
    )

    fig, ax = plt.subplots(figsize=(24, 20))
    sns.heatmap(df, ax=ax)
    plt.tight_layout()
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close(fig)
    
def parse_classification(classification_file, taxid_to_name):
    """
    
    """
    with open(classification_file) as f:
        print("contig_name,taxid,species_name")
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 3:
                continue
            # Kraken2 classification format is: C/U  contig  taxid  ...
            status = parts[0]
            if status != 'C':  # Only classified lines
                continue
            contig = parts[1]
            taxid = parts[2]
            length = parts[3]
            species_name = taxid_to_name.get(taxid, "Unknown")
            print(f"{contig},{taxid},{species_name}")
            
def filter_report(report, panel_map, output_csv = 'filtered_report.csv'):
    """
    Takes a report DataFrame and filters it based on the keep file.
    """

    # Get the set of taxonomy IDs to keep
    keep_ids = set(panel_map["taxonomy_id"])

    # Filter report
    filtered_report = report[report["taxid"].isin(keep_ids)]
    
    read_count_report = filtered_report.copy()
    
    # Split 'sample_name' into 'barcode' and 'Run'
    read_count_report["run"] = (
        read_count_report["sample_name"]
        .str.split("_", n=1)
        .str[1]
        )

    read_count_report["barcode"] = (read_count_report["sample_name"]
                                  .str.extract(r'barcode(\d+)')[0]
                                  .astype(int)
                                  )
    
    read_count_report.drop(columns=["sample_name"], inplace=True)
    
    cols = ["run", "barcode"] + [c for c in read_count_report.columns if c not in ["run", "barcode"]]
    read_count_report = read_count_report[cols]
    
    read_count_report.to_csv(output_csv, index=False, header=True)

    return filtered_report   
            
#### Main Script ####            
if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Usage: python kraken2_analysis.py '*classification.txt' '*report.txt' panel_map.tsv")
        sys.exit(1)

    # Get patterns to match classification and report files from command line arguments
    classification_pattern = sys.argv[1]
    report_pattern = sys.argv[2]
    panel_map_path = sys.argv[3]
    
    # Read in Kraken2 all report files and all classification files
    report_files = glob.glob(report_pattern)
    classification_files = glob.glob(classification_pattern)
    
    print(f"panel map path: {panel_map_path}")
    
    # Read in panel map
    panel_map = pd.read_csv(panel_map_path, sep="\t")
    
    # Combine all report files into a single DataFrame
    report_header = ['percentage', 'reads', 'reads_taxon', 'taxon', 'taxid', 'name']
    reports_combined = load_report_dfs(report_files, report_header)
    
    # Create a CSV file with the taxid and species name for each classification
    get_domain_counts(reports_combined)
    
    # Create a CSV file with counts of each species per sample
    species_mat = get_species_matrix(reports_combined)
    
    # Filter data to only include panel species
    filtered_report = filter_report(reports_combined, panel_map)
    
    # Create filtered species matrix
    species_mat_filt = get_species_matrix(filtered_report, 'species_matrix_filt.csv')
    
    # Create a heatmap of the species matrix
    create_heatmap(species_mat_filt)
    
    # Create a dictionary mapping taxids to names
    taxid_to_name = load_taxid_to_name(reports_combined)
    
    # Parse the classification files and print the results
    #parse_classification(classification_files, taxid_to_name)
