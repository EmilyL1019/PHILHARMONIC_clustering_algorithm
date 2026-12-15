import logging
from pathlib import Path

import networkx as nx
import pandas as pd

logger = logging.getLogger(__name__)

# Convert a PPI network into a NetworkX graph to allow us to extract induced subgraphs
def build_networkx_graph(graph):
    network = nx.Graph()
    for neighbors in graph.values():
        for edge in neighbors:
            network.add_edge(edge.u, edge.v)
    return network


# Collect the proteins from the mapped clusters
def parse_proteins(protein_string):
    if pd.isna(protein_string) or not protein_string:
        return []

    return [
        protein.strip()
        for protein in protein_string.split(";")
        if protein.strip()
    ]


# Extract the induced graph from the orginal NetworkX graph
def extract_induced_subgraph(network, proteins):
    missing_proteins = set(proteins) - set(network.nodes)
    present_proteins = set(proteins) & set(network.nodes)
    subgraph = network.subgraph(present_proteins).copy()
    return subgraph, missing_proteins


# Load graph from file
def load_graph(graph_file):
    if Path(graph_file).is_file():
        return nx.read_graphml(graph_file)
    else:
        logger.info("%s does not exist", graph_file)
        return None


# Save the output graphs to a given directory
def save_subgraphs(subgraph_A, subgraph_B, cluster_id, output_dir):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    nx.write_graphml(subgraph_A, output_dir / f"{cluster_id}_species_A.graphml")
    nx.write_graphml(subgraph_B, output_dir / f"{cluster_id}_species_B.graphml")


# Load protein correspondences for a specific cluster.
def load_node_mapping(mapping_file, cluster_proteins):
    mapping_data = pd.read_csv(mapping_file, sep="\t")
    # Keep only Species A proteins belonging to this cluster
    cluster_mapping = mapping_data[mapping_data["species_A_id"].isin(list(cluster_proteins))]
    # Create Species A -> Species B dictionary
    protein_mapping = dict(
        zip(
            cluster_mapping["species_A_id"],
            cluster_mapping["species_B_id"]
        )
    )
    logger.info("Loaded %d protein correspondences for %s", len(protein_mapping), mapping_file)
    return protein_mapping


# Create the summary metric file
def write_subgraph_summary(summary, output_file):
    summary_df = pd.DataFrame(summary)
    summary_df.to_csv(output_file, sep=",", index=False)
    logger.info("Subgraph summary saved to %s", output_file)


# Call all processes
def create_subgraph(species_A_graph, species_B_graph, cluster_mapping_file, output_dir):
    # Create output directory
    output_dir = Path(output_dir)
    subgraphs_dir = output_dir / "subgraphs"
    subgraphs_dir.mkdir(parents=True, exist_ok=True)

    # Convert both PPI networks to NetworkX graphs
    network_A = build_networkx_graph(species_A_graph)
    network_B = build_networkx_graph(species_B_graph)

    # Load cluster_mapping file
    cluster_mapping = pd.read_csv(cluster_mapping_file, sep=",")
    summary = []

    # Process each cluster
    for _, row in cluster_mapping.iterrows():
        cluster_id = row["cluster_id"]
        logger.info("Extracting subgraphs for cluster %s", cluster_id)

        # Get protein lists for both species
        proteins_A = parse_proteins(row["species_A_proteins"])
        proteins_B = parse_proteins(row["species_B_proteins"])

        # Extract induced subgraphs
        subgraph_A, missing_A = extract_induced_subgraph(network_A, proteins_A)
        subgraph_B, missing_B = extract_induced_subgraph(network_B, proteins_B)

        # Save both subgraphs
        save_subgraphs(subgraph_A, subgraph_B, cluster_id, subgraphs_dir)

        # Collect summary information
        summary.append({
            "cluster_id": cluster_id,
            "species_A_nodes": subgraph_A.number_of_nodes(),
            "species_A_edges": subgraph_A.number_of_edges(),
            "species_B_nodes": subgraph_B.number_of_nodes(),
            "species_B_edges": subgraph_B.number_of_edges(),
            "species_A_missing": len(missing_A),
            "species_B_missing": len(missing_B),
            "mapping_coverage": row["mapping_coverage"]
        })

    # Write summary file
    write_subgraph_summary(summary, output_dir / "subgraph_summary.csv")
    logger.info("Subgraph extraction completed.")
