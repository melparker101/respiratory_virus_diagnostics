import pandas as pd

# Load files
mapping = pd.read_csv("mapping_pipeline_results.csv")
kraken = pd.read_csv("filtered_report.csv")
panel_map = pd.read_csv("panel_species_map.tsv", sep="\t")

# Clean column names
mapping.columns = mapping.columns.str.strip()
kraken.columns = kraken.columns.str.strip()
panel_map.columns = panel_map.columns.str.strip()

# # Remove multiple rows of taxid
# panel_lookup = (
#     panel_map[["taxonomy_id", "panel_label"]]
#     .dropna(subset=["taxonomy_id"])
#     .drop_duplicates(subset=["taxonomy_id"], keep="first")
#     .rename(columns={"panel_label": "panel_pathogen"})
# )

# Remove multiple rows of taxid
panel_lookup = (
    panel_map[["taxonomy_id", "panel_label"]]
    .rename(columns={"panel_label": "panel_pathogen"})
)

# Merge panel_pathogen onto Kraken results
merged = kraken.merge(
    panel_lookup,
    left_on="taxid",
    right_on="taxonomy_id",
    how="left"
)

# Optional cleanup
merged = merged.drop(columns=["taxonomy_id"], errors="ignore")

# Save
merged.to_csv("filtered_report_with_panel.csv", index=False)

kraken = merged

# Make sure join columns are the same type
mapping["barcode"] = mapping["barcode"].astype(str)
kraken["barcode"] = kraken["barcode"].astype(str)

# Rename Kraken columns
kraken = kraken.rename(columns={
    "name": "kraken2_species",
    "reads": "kraken2_reads",
    "percentage": "kraken2_percentage",
    "run": "Run",
    "panel_pathogen": "pathogen"
})


# Merge on Run + barcode + pathogen/species
merged = mapping.merge(
    kraken[["Run", "barcode", "pathogen", "kraken2_species", "kraken2_reads", "kraken2_percentage"]],
    on=["Run", "barcode", "pathogen"],
    how="left"
)

# Remove duplicate rows, e.g. from reads from a sample classified as different enteroviruses
merged["kraken2_reads"] = merged["kraken2_reads"].fillna(0)
merged = merged.loc[
    merged.groupby(["Run", "barcode", "pathogen"])["kraken2_reads"].idxmax()
]

# Optional: keep columns in a nicer order
# front_cols = [
#     "Run", "barcode", "pathogen",
#     "kraken2_species", "kraken2_reads", "kraken2_percentage"
# ]
# other_cols = [c for c in merged.columns if c not in front_cols]
# merged = merged[front_cols + other_cols]

merged.to_csv("kraken2_with_panel_pathogen.csv", index=False)