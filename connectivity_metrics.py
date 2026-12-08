import logging
import subprocess
from pathlib import Path

import pandas as pd
from Bio import SeqIO

import map_clusters

logger = logging.getLogger(__name__)


def extract_graph_pair_fastas(species_A_accession, species_A_fasta, species_A_graph, species_B_accession, species_B_fasta, species_B_graph, output_dir):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Collect all protein IDs from each graph
    species_A_nodes = set(species_A_graph.nodes())
    species_B_nodes = set(species_B_graph.nodes())

    # Load original protein sequences
    species_A_sequences = {
        record.id: record
        for record in SeqIO.parse(species_A_fasta, "fasta")
    }

    species_B_sequences = {
        record.id: record
        for record in SeqIO.parse(species_B_fasta, "fasta")
    }

    # Extract sequences belonging to Species A graph
    sequences_A = [
        species_A_sequences[node]
        for node in species_A_nodes
        if node in species_A_sequences
    ]

    # Extract sequences belonging to Species B graph
    sequences_B = [
        species_B_sequences[node]
        for node in species_B_nodes
        if node in species_B_sequences
    ]

    # Save FASTA files
    print(f"{species_A_accession}, {type(species_A_accession)}")
    output_A = output_dir / f"{species_A_accession}_subgraph.fasta"
    output_B = output_dir / f"{species_B_accession}_subgraph.fasta"

    SeqIO.write(sequences_A, output_A, "fasta")
    SeqIO.write(sequences_B, output_B, "fasta")

    return output_A, output_B


def calculate_mash(species_A_accession, species_A_fasta, species_A_graph, species_B_accession, species_B_fasta, species_B_graph, output_dir):
    # Extract all graph nodes and their protein sequences
    species_A_fasta, species_B_fasta = extract_graph_pair_fastas(species_A_accession, species_A_fasta, species_A_graph, species_B_accession, species_B_fasta, species_B_graph, output_dir)

    # Check whether either FASTA is empty
    num_A_sequences = sum(1 for _ in SeqIO.parse(species_A_fasta, "fasta"))
    num_B_sequences = sum(1 for _ in SeqIO.parse(species_B_fasta, "fasta"))

    if num_A_sequences == 0 or num_B_sequences == 0:
        logger.warning("Cannot calculate MASH: one or both subgraphs are empty.")
        return float("nan")

    # Create Mash sketches
    species_A_sketch = Path(output_dir) / str(species_A_accession)
    species_B_sketch = Path(output_dir) / str(species_B_accession)

    subprocess.run(
        ["mash", "sketch", "-a", "-o", str(species_A_sketch), str(species_A_fasta)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=True
    )

    subprocess.run(
        ["mash", "sketch", "-a", "-o", str(species_B_sketch), str(species_B_fasta)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=True
    )

    # Calculate Mash distance
    mash_result = subprocess.run(
        [
            "mash", "dist",
            str(species_A_sketch) + ".msh",
            str(species_B_sketch) + ".msh"
        ],
        capture_output=True,
        text=True,
        check=True
    )

    # Extract Mash distance, p-value, and matching hashes
    fields = mash_result.stdout.strip().split("\t")

    mash_distance = float(fields[2])
    return mash_distance


# Calculate connectivity metrics for one cluster
def calculate_connectivity_metrics(species_A_accession, species_A_cluster_id, species_A_fasta, species_A_subgraph, species_B_accession, species_B_fasta, species_B_subgraph, mapped_species_B_graph, output_dir):
    # Get number of nodes from both graphs
    num_A_nodes = species_A_subgraph.number_of_nodes()
    num_B_nodes = mapped_species_B_graph.number_of_nodes()
    # Get edges from both graphs
    edges_A = {tuple(sorted(edge)) for edge in species_A_subgraph.edges()}
    edges_B = {tuple(sorted(edge)) for edge in mapped_species_B_graph.edges()}

    num_A_edges = len(edges_A)
    num_B_edges = len(edges_B)
    # Compare edges
    num_shared_edges = len(edges_A & edges_B)
    # Edge preservation is the ratio of the number of shared edges to the number of edges in species A's subgraph
    edge_preservation = (num_shared_edges / num_A_edges if num_A_edges > 0 else 0)
    # Precision is the ratio of the number of shared edges to the number of edges in species B's subgraph
    precision = (num_shared_edges / num_B_edges if num_B_edges > 0 else 0)
    fp = num_B_edges - num_shared_edges
    fn = num_A_edges - num_shared_edges
    f1_denom = 2 * num_shared_edges + fp + fn
    f1_score = (2 * num_shared_edges) / f1_denom if f1_denom > 0 else 0
    union_edges = num_A_edges + num_B_edges - num_shared_edges
    jaccard_similarity = (num_shared_edges / union_edges if union_edges > 0 else 0)
    # Edge density is the ratio of the edge count * 2 to the largest possible number of edges within the graph
    edge_density_A = ((2 * num_A_edges) / (num_A_nodes * (num_A_nodes - 1)) if num_A_nodes > 1 else 0)
    edge_density_B = ((2 * num_B_edges) / (num_B_nodes * (num_B_nodes - 1)) if num_B_nodes > 1 else 0)
    # Mapping coverage is the percentage of original cluster proteins successfully mapped
    mapping_coverage = (
        len(set(mapped_species_B_graph.nodes()) & set(species_A_subgraph.nodes()))
        / num_A_nodes * 100
        if num_A_nodes > 0 else 0
    )
    logger.info("Calculating mash")
    mash_metrics = calculate_mash(species_A_accession, species_A_fasta, species_A_subgraph, species_B_accession, species_B_fasta, species_B_subgraph, output_dir)

    return {
        "species_A_cluster_id": species_A_cluster_id,
        "species_A_nodes": num_A_nodes,
        "species_B_nodes": num_B_nodes,
        "species_A_edges": num_A_edges,
        "species_B_edges": num_B_edges,
        "shared_edges": num_shared_edges,
        "edge_preservation": edge_preservation,
        "precision": precision,
        "f1_score": f1_score,
        "jaccard_similarity": jaccard_similarity,
        "edge_density_A": round(edge_density_A, 4),
        "edge_density_B": round(edge_density_B, 4),
        "mapping_coverage": mapping_coverage,
        "MASH_distance": mash_metrics
    }


# Write the metrics to a file
def write_connectivity_metrics(connectivity_results, output_file):
    results_df = pd.DataFrame(connectivity_results)
    results_df.to_csv(output_file, sep=",", index=False)
    logger.info("Connectivity metrics saved to %s", output_file)


# Summary metrics of entire mapping
def summarize_connectivity_metrics(connectivity_results, output_dir):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    df = pd.DataFrame(connectivity_results)
    # Metrics to summarize
    metrics = [
        "edge_preservation",
        "precision",
        "f1_score",
        "jaccard_similarity",
        "edge_density_A",
        "edge_density_B",
        "mapping_coverage",
        "MASH_distance",
    ]

    # Convert metric columns to numeric
    df[metrics] = df[metrics].apply(pd.to_numeric, errors="coerce")

    # Overall descriptive statistics
    summary = df[metrics].describe().T
    summary = summary[["mean", "50%", "std", "min", "max"]]
    summary.columns = ["mean", "median", "std", "min", "max"]
    summary.index.name = "metric"
    summary.to_csv(output_dir / "overall_summary.csv")

    # Top 10 co-clusters by F1 score
    top_100 = df.nlargest(100, "f1_score")
    top_100.to_csv(output_dir / "top_100_coclusters.csv", index=False)

    # Bottom 10 co-clusters by F1 score
    bottom_100 = df.nsmallest(100, "f1_score")
    bottom_100.to_csv(output_dir / "bottom_100_coclusters.csv", index=False)

    # Categorize co-clusters by F1 score
    bins = [0, 0.25, 0.50, 0.75, 1.0]
    labels = [
        "Low (0-0.25)",
        "Moderate (0.25-0.50)",
        "High (0.50-0.75)",
        "Very high (0.75-1.0)",
    ]

    df["F1_category"] = pd.cut(
        df["f1_score"],
        bins=bins,
        labels=labels,
        include_lowest=True
    )

    categories = (
        df["F1_category"]
        .value_counts(sort=False)
        .rename_axis("F1_category")
        .reset_index(name="number_of_coclusters")
    )

    categories["percentage"] = (
        categories["number_of_coclusters"]
        / df["f1_score"].notna().sum()
        * 100
    ).round(2)

    categories.to_csv(
        output_dir / "cocluster_categories.csv",
        index=False
    )

    logger.info("Connectivity summary saved to %s", output_dir)
    return summary, top_100, bottom_100, categories
