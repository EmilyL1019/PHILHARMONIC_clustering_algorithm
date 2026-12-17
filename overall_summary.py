
import os
import pandas as pd
import matplotlib.pyplot as plt

BASE_DIR = (
    "/Users/emilylight/Desktop/CSResearch/PHILHARMONIC_Stuff/"
    "PHILHARMONIC_clustering_algorithm/example_runs"
)

results = []

# Metric names as they appear in overall_summary.csv
METRICS = {
    "mash_distance": "mean_MASH_distance",
    "f1_score": "mean_F1_score",
    "isorank_f1_score": "mean_IsoRank_F1_score"
}

for root, dirs, files in os.walk(BASE_DIR):
    if "overall_summary.csv" not in files:
        continue

    csv_path = os.path.join(root, "overall_summary.csv")

    try:
        df = pd.read_csv(csv_path)

        # Normalize metric names to avoid capitalization issues
        df["metric_normalized"] = (
            df["metric"].astype(str).str.strip().str.lower()
        )

        pair_name = os.path.basename(os.path.dirname(root))

        pair_results = {
            "species_pair": pair_name
        }

        for metric, output_column in METRICS.items():

            metric_row = df[
                df["metric_normalized"] == metric
            ]

            if metric_row.empty:
                print(f"Missing {metric}: {csv_path}")
                pair_results[output_column] = None
            else:
                pair_results[output_column] = (
                    metric_row.iloc[0]["mean"]
                )

        results.append(pair_results)

    except Exception as e:
        print(f"Error reading {csv_path}: {e}")


# Create combined results DataFrame
results_df = pd.DataFrame(results)

if results_df.empty:
    print("No species pair results found.")
    exit()


# Save combined CSV
combined_csv = os.path.join(
    BASE_DIR,
    "all_species_pair_metrics.csv"
)

results_df.to_csv(combined_csv, index=False)

print(f"\nSpecies pairs analyzed: {len(results_df)}")
print(f"Combined CSV saved: {combined_csv}")


# Generate individual CSV files and charts
PLOTS = [
    {
        "column": "mean_MASH_distance",
        "filename": "MASH_distance",
        "label": "Mean MASH Distance",
        "title": "Mean MASH Distance Across Fungal Species Comparisons",
        "ascending": False
    },
    {
        "column": "mean_F1_score",
        "filename": "F1_score",
        "label": "Mean F1 Score",
        "title": "Mean F1 Score Across Fungal Species Comparisons",
        "ascending": False
    },
    {
        "column": "mean_IsoRank_F1_score",
        "filename": "IsoRank_F1_score",
        "label": "Mean IsoRank F1 Score",
        "title": "Mean IsoRank F1 Score Across Fungal Species Comparisons",
        "ascending": False
    }
]


for plot in PLOTS:

    column = plot["column"]

    # Remove missing values and sort
    metric_df = results_df[
        ["species_pair", column]
    ].dropna()

    metric_df = metric_df.sort_values(
        by=column,
        ascending=plot["ascending"]
    )

    if metric_df.empty:
        print(f"No values found for {column}")
        continue

    # Save individual CSV
    output_csv = os.path.join(
        BASE_DIR,
        f"all_species_pair_{plot['filename']}.csv"
    )

    metric_df.to_csv(output_csv, index=False)

    # Generate chart
    plt.figure(figsize=(16, 8))

    plt.bar(
        metric_df["species_pair"],
        metric_df[column]
    )

    plt.xlabel("Species Pair")
    plt.ylabel(plot["label"])
    plt.title(plot["title"])

    plt.xticks(rotation=90, fontsize=6)

    plt.tight_layout()

    output_chart = os.path.join(
        BASE_DIR,
        f"all_species_pair_{plot['filename']}.png"
    )

    plt.savefig(output_chart, dpi=300)
    plt.close()

    print(f"\n{plot['label']}")
    print(f"CSV saved: {output_csv}")
    print(f"Chart saved: {output_chart}")

    print("\nTop 10 species pairs:")
    print(metric_df.head(10).to_string(index=False))

print("\nFinished generating all metric comparisons.")
