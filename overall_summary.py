
import os
import pandas as pd
import matplotlib.pyplot as plt

BASE_DIR = (
    "/Users/emilylight/Desktop/CSResearch/PHILHARMONIC_Stuff/"
    "PHILHARMONIC_clustering_algorithm/example_runs"
)

results = []

for root, dirs, files in os.walk(BASE_DIR):
    if "overall_summary.csv" not in files:
        continue

    csv_path = os.path.join(root, "overall_summary.csv")

    try:
        df = pd.read_csv(csv_path)

        MASH_row = df[df["metric"] == "MASH_distance"]

        if MASH_row.empty:
            print(f"Missing MASH_distance: {csv_path}")
            continue

        mean_MASH = MASH_row.iloc[0]["mean"]

        pair_name = os.path.basename(os.path.dirname(root))

        results.append({
            "species_pair": pair_name,
            "mean_MASH_distance": mean_MASH
        })

    except Exception as e:
        print(f"Error reading {csv_path}: {e}")

results_df = pd.DataFrame(results)

if results_df.empty:
    print("No MASH distances found.")
    exit()

results_df = results_df.sort_values(
    by="mean_MASH_distance",
    ascending=False
)

output_csv = os.path.join(BASE_DIR, "all_species_pair_MASH_distances.csv")
results_df.to_csv(output_csv, index=False)

plt.figure(figsize=(16, 8))

plt.bar(
    results_df["species_pair"],
    results_df["mean_MASH_distance"]
)

plt.xlabel("Species Pair")
plt.ylabel("Mean MASH Distance")
plt.title("Mean MASH Distance Across Fungal Species Comparisons")
plt.xticks(rotation=90, fontsize=6)
plt.tight_layout()

output_chart = os.path.join(BASE_DIR, "all_species_pair_MASH_distance_scores.png")
plt.savefig(output_chart, dpi=300)
plt.close()

print(f"Species pairs analyzed: {len(results_df)}")
print(f"CSV saved: {output_csv}")
print(f"Chart saved: {output_chart}")

print("\nTop 10 species pairs (highest MASH distance):")
print(results_df.head(10).to_string(index=False))
