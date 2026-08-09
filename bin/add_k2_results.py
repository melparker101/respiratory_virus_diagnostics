import sys
from pathlib import Path
import pandas as pd

# Read input files
report_files = sys.argv[1:-2]
mapping = pd.read_csv(sys.argv[-2])
panel_map = pd.read_csv(sys.argv[-1], sep="\t")

# Clean common tables
mapping.columns = mapping.columns.str.strip()
panel_map.columns = panel_map.columns.str.strip()

panel_lookup = (
    panel_map[["taxonomy_id", "panel_label"]]
    .rename(columns={"panel_label": "panel_pathogen"})
)

# Start with the mapping table
merged = mapping.copy()
merged["barcode"] = merged["barcode"].astype(str)

# Process each classifier report
for report_file in report_files:

    classifier = Path(report_file).stem.replace("_k2_filtered_report", "")
    report = pd.read_csv(report_file)

    report.columns = report.columns.str.strip()

    report = report.merge(
        panel_lookup,
        left_on="taxid",
        right_on="taxonomy_id",
        how="left"
    ).drop(columns=["taxonomy_id"], errors="ignore")

    report["barcode"] = report["barcode"].astype(str)

    report = report.rename(columns={
        "name": f"{classifier}_species",
        "reads": f"{classifier}_reads",
        "percentage": f"{classifier}_percentage",
        "run": "Run",
        "panel_pathogen": "pathogen"
    })

    keep_cols = [
        "Run",
        "barcode",
        "pathogen",
        f"{classifier}_species",
        f"{classifier}_reads",
        f"{classifier}_percentage",
    ]

    tmp = merged.merge(
        report[keep_cols],
        on=["Run", "barcode", "pathogen"],
        how="left"
    )

    # Keep highest-read assignment for duplicate pathogens
    tmp[f"{classifier}_reads"] = tmp[f"{classifier}_reads"].fillna(0)

    tmp = tmp.loc[
        tmp.groupby(["Run", "barcode", "pathogen"])[f"{classifier}_reads"].idxmax()
    ]

    merged = tmp

merged.to_csv("k2_classifier_results.csv", index=False)