import logging

import networkx as nx
import pandas as pd

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S"
)

logger = logging.getLogger(__name__)

# Create protein mapping from the ISORank results
def build_protein_mapping(isorank_data):
    protein_mapping = dict(
        zip(
            isorank_data["species_A_id"],
            isorank_data["species_B_id"]
        )
    )

    return protein_mapping


def mapping(clusters, isorank_data):
    protein_mapping = build_protein_mapping(isorank_data)
    cluster_results = {}
    for cluster_id, cluster_data in clusters.items():
        logger.info("Cluster_id: %s", cluster_id)
        members = cluster_data["members"]
        mapped_proteins = []
        unmapped_proteins = []
        for protein in members:
            if protein in protein_mapping:
                mapped_proteins.append(protein_mapping[protein])
            else:
                unmapped_proteins.append(protein)
        cluster_results[cluster_id] = {
            "species_A_proteins": members,
            "species_B_proteins": mapped_proteins,
            "unmapped_species_A": unmapped_proteins
        }
        if len(cluster_results) == 1:
            logger.info("First cluster result: %s", cluster_results[cluster_id])
    logger.info("Number of cluster results: %d", len(cluster_results))

    return cluster_results


# Write cluster mapping results to a csv file
def write_cluster_mapping(cluster_results, output_file):
    results = []

    for cluster_id, cluster_data in cluster_results.items():
        species_A_proteins = cluster_data["species_A_proteins"]
        species_B_proteins = cluster_data["species_B_proteins"]
        unmapped_proteins = cluster_data["unmapped_species_A"]
        species_A_size = len(species_A_proteins)
        species_B_size = len(set(species_B_proteins))
        mapped_count = species_A_size - len(unmapped_proteins)
        # Calculate mapping coverage
        if species_A_size > 0:
            mapping_coverage = (mapped_count / species_A_size) * 100
        else:
            mapping_coverage = 0.0

        results.append({
            "cluster_id": cluster_id,
            "species_A_proteins": ";".join(species_A_proteins),
            "species_B_proteins": ";".join(species_B_proteins),
            "species_A_size": species_A_size,
            "species_B_size": species_B_size,
            "mapped_count": mapped_count,
            "unmapped_species_A": ";".join(unmapped_proteins),
            "mapping_coverage": mapping_coverage
        })

    results_df = pd.DataFrame(results)
    results_df.to_csv(output_file, sep=",", index=False)
    logger.info("Cluster mapping results saved to %s", output_file)


# Save unmapped proteins to a file
def write_unmapped_proteins(cluster_results, output_file):
    results = []

    for cluster_id, cluster_data in cluster_results.items():
        unmapped_proteins = cluster_data["unmapped_species_A"]
        results.append({
            "cluster_id": cluster_id,
            "unmapped_protein_count": len(unmapped_proteins),
            "unmapped_proteins": ";".join(unmapped_proteins)
        })
    results_df = pd.DataFrame(results)
    results_df.to_csv(output_file, sep=",", index=False)
    logger.info("Unmapped proteins saved to %s", output_file)


# Map clusters and format output
def mapping_cluster_results(clusters, isorank_data, mapped_file, unmapped_file):
    cluster_results = mapping(clusters, isorank_data)
    write_cluster_mapping(cluster_results, mapped_file)
    write_unmapped_proteins(cluster_results, unmapped_file)


# Translate Species B protein IDs into Species A IDs.
def map_species_B_nodes(species_B_graph, protein_mapping):
    # Reverse the mapping: Species B -> Species A
    reverse_mapping = { species_B: species_A
        for species_A, species_B in protein_mapping.items()
    }
    # Keep only nodes that have a correspondence
    mapped_nodes = { species_B: species_A
        for species_B, species_A in reverse_mapping.items()
        if species_B in species_B_graph
    }
    # Relabel the graph
    mapped_graph = nx.relabel_nodes(species_B_graph.subgraph(mapped_nodes).copy(), mapped_nodes)
    return mapped_graph


# Load protein correspondences for a specific cluster.
def load_node_mapping(mapping_file, cluster_proteins, cluster_id):
    mapping_data = pd.read_csv(mapping_file, sep="\t")

    # Keep only Species A proteins belonging to this cluster
    cluster_mapping = mapping_data[
        mapping_data["species_A_id"].isin(list(cluster_proteins))
    ]

    # Create Species A -> Species B dictionary
    protein_mapping = dict(zip(cluster_mapping["species_A_id"], cluster_mapping["species_B_id"]))

    logger.info(f"Loaded %d protein correspondences for cluster %s", len(protein_mapping), cluster_id)
    return protein_mapping


def find_species_B_cluster(species_A_cluster_id, species_A_clusters, species_B_clusters, isorank_data):
    # Get proteins belonging to the Species A cluster
    species_A_proteins = set(species_A_clusters[species_A_cluster_id])

    # Get IsoRank mappings for proteins in this Species A cluster
    cluster_mappings = isorank_data[isorank_data["species_A_id"].isin(species_A_proteins) ]

    mapped_species_B = set(cluster_mappings["species_B_id"])

    if not mapped_species_B:
        return None, 0

    # Find the Species B cluster with the greatest overlap
    cluster_overlaps: dict[str, int] = {}

    for species_B_cluster_id, proteins in species_B_clusters.items():
        overlap = len(mapped_species_B & set(proteins))
        cluster_overlaps[str(species_B_cluster_id)] = overlap

    if not cluster_overlaps:
        return None, 0

    best_species_B_cluster = max(
        cluster_overlaps,
        key=lambda cluster_id: cluster_overlaps[cluster_id]
    )

    best_overlap = cluster_overlaps[best_species_B_cluster]

    return best_species_B_cluster, best_overlap
