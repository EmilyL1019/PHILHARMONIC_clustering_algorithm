import logging

import pandas as pd

import map_clusters

logger = logging.getLogger(__name__)


# Extract connectivity metrics for one cluster
def extract_connectivity_results(species_A_clusters, species_A_subgraph, species_B_subgraph, protein_mapping):
    cluster_id = species_A_clusters.stem.replace("_species_A", "")
    # Keep only mappings whose Species B proteins exist in the subgraph
    protein_mapping = {species_A: species_B
           for species_A, species_B in protein_mapping.items()
           if species_B in species_B_subgraph}

    if not protein_mapping:
        logger.warning("No mapped proteins found for cluster %s. Skipping.", cluster_id)
        return None

    # Restrict Species A to successfully mapped proteins
    species_A_subgraph = species_A_subgraph.subgraph(protein_mapping.keys()).copy()

    # Map Species B nodes to Species A IDs
    mapped_species_B = map_clusters.map_species_B_nodes(species_B_subgraph, protein_mapping)
    # Calculate connectivity metrics
    metrics = calculate_connectivity_metrics(species_A_subgraph, species_B_subgraph, mapped_species_B)
    metrics["cluster_id"] = cluster_id
    return metrics


# Calculate connectivity metrics for one cluster
def calculate_connectivity_metrics(species_A_subgraph, species_B_subgraph, mapped_species_B_graph):
    # Get number of nodes from both graphs
    num_A_nodes = species_A_subgraph.number_of_nodes()
    num_B_nodes = species_B_subgraph.number_of_nodes()
    # Get edges from both graphs
    edges_A = species_A_subgraph.edges()
    edges_B = species_B_subgraph.edges()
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
    edge_density_B = ((2 * num_B_edges) / (num_B_nodes * (num_B_nodes - 1)) if num_A_nodes > 1 else 0)
    # Mapping coverage is the percentage of original cluster proteins successfully mapped
    mapping_coverage = ((mapped_species_B_graph.number_of_nodes() / num_A_nodes * 100) if num_A_nodes > 0 else 0)

    return {
        "species_A_nodes": num_A_nodes,
            "species_B_nodes": num_B_nodes,
            "species_A_edges": num_A_edges,
            "species_B_edges": num_B_edges,
            "shared_edges": num_shared_edges,
            "edge_preservation": edge_preservation,
            "precision": precision,
            "f1_score": f1_score,
            "jaccard_similarity": jaccard_similarity,
            "edge_density_A": edge_density_A,
            "edge_density_B": edge_density_B,
            "mapping_coverage": mapping_coverage
        }


# Write the metrics to a file
def write_connectivity_metrics(connectivity_results, output_file):
    results_df = pd.DataFrame(connectivity_results)
    results_df.to_csv(output_file, sep=",", index=False)
    logger.info("Connectivity metrics saved to %s", output_file)
