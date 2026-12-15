
import logging
from pathlib import Path

import networkx as nx
import pandas as pd

import map_clusters

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s"
)
logger = logging.getLogger(__name__)

BASE_DIR = Path(__file__).resolve().parent
RESULTS_DIR = BASE_DIR / "example_runs"


def calculate_isorank_f1(
    species_A_graph,
    species_B_graph,
    protein_mapping
):
    """
    Calculate F1 using only proteins with IsoRank correspondences.
    Species B nodes are translated into Species A protein IDs.
    """

    mapped_species_B = map_clusters.map_species_B_nodes(
        species_B_graph,
        protein_mapping
    )

    # Proteins present in both graphs after mapping.
    homologous_nodes = (
        set(species_A_graph.nodes()) &
        set(mapped_species_B.nodes())
    )

    # Restrict both graphs to homologous proteins.
    homologous_A = species_A_graph.subgraph(homologous_nodes)
    homologous_B = mapped_species_B.subgraph(homologous_nodes)

    edges_A = {
        tuple(sorted(edge))
        for edge in homologous_A.edges()
    }

    edges_B = {
        tuple(sorted(edge))
        for edge in homologous_B.edges()
    }

    shared_edges = edges_A & edges_B

    denominator = len(edges_A) + len(edges_B)

    f1_score = (
        (2 * len(shared_edges)) / denominator
        if denominator > 0
        else 0.0
    )

    return {
        "Isorank_nodes": len(homologous_nodes),
        "Isorank_edges_A": len(edges_A),
        "Isorank_edges_B": len(edges_B),
        "Isorank_shared_edges": len(shared_edges),
        "Isorank_F1_Score": f1_score
    }


def process_pair(pair_dir):

    metrics_file = pair_dir / "connectivity_metrics.csv"
    isorank_file = pair_dir / "isorank_results.tsv"
    subgraphs_dir = pair_dir / "subgraphs"

    if not metrics_file.exists():
        logger.warning("Missing connectivity_metrics.csv: %s", pair_dir)
        return

    if not isorank_file.exists():
        logger.warning("Missing isorank_results.tsv: %s", pair_dir)
        return

    if not subgraphs_dir.exists():
        logger.warning("Missing subgraphs directory: %s", pair_dir)
        return

    metrics_df = pd.read_csv(metrics_file)
    isorank_data = pd.read_csv(isorank_file, sep="\t")

    required_columns = {
        "species_A_id",
        "species_B_id"
    }

    if not required_columns.issubset(isorank_data.columns):
        logger.error("Unexpected IsoRank columns in %s", isorank_file)
        return

    # Identify existing graph pairs.
    results = {}

    for species_A_file in subgraphs_dir.glob("*_species_A.graphml"):

        cluster_id = species_A_file.name.removesuffix("_species_A.graphml")

        species_B_file = subgraphs_dir / f"{cluster_id}_species_B.graphml"

        if not species_B_file.exists():
            logger.warning("Missing Species B graph for cluster %s", cluster_id)
            continue

        # Match the cluster to the existing metrics row.
        row_indices = metrics_df.index[
            metrics_df["species_A_cluster_id"].astype(str) == cluster_id
        ]

        if len(row_indices) == 0:
            logger.warning("Cluster %s not found in metrics CSV", cluster_id)
            continue

        species_A_graph = nx.read_graphml(species_A_file)
        species_B_graph = nx.read_graphml(species_B_file)

        # Restrict IsoRank correspondences to proteins in this A cluster.
        protein_mapping = map_clusters.load_node_mapping(
            isorank_file,
            list(species_A_graph.nodes()),
            cluster_id
        )

        result = calculate_isorank_f1(
            species_A_graph,
            species_B_graph,
            protein_mapping
        )

        results[cluster_id] = result

        for column, value in result.items():
            metrics_df.loc[row_indices, column] = value

    if results:
        metrics_df.to_csv(metrics_file, index=False)
        logger.info(
            "Updated %s with IsoRank F1 metrics for %d clusters",
            metrics_file,
            len(results)
        )
    else:
        logger.warning("No clusters processed in %s", pair_dir)


def main():

    pair_dirs = [
        path for path in RESULTS_DIR.iterdir()
        if path.is_dir()
    ]

    logger.info("Found %d species-pair directories", len(pair_dirs))

    for pair_dir in pair_dirs:
        logger.info("Processing %s", pair_dir.name)

        try:
            process_pair(pair_dir)
        except Exception:
            logger.exception("Failed to process %s", pair_dir.name)


if __name__ == "__main__":
    main()
