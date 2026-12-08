import json
import logging
from collections import Counter
from pathlib import Path

import pandas as pd
from Bio import SeqIO


class edge:
    def __init__(self, u, v, weight):
        self.u = u
        self.v = v
        self.weight = weight

# Build a graph from a ppi network file
def load_graph(ppi_file):
    graph = {}
    content = pd.read_csv(ppi_file, sep='\t')

    # Iterate through rows to build edges
    for _, row in content.iterrows():
        u = str(row.iloc[0])
        v = str(row.iloc[1])
        weight = row.iloc[2]
        # Create a new single edge instance
        new_edge = edge(u, v, weight)

        # Map the edge to the first endpoint
        if u not in graph:
            graph[u] = []
        graph[u].append(new_edge)

        # Map the edge to the second endpoint
        if v not in graph:
            graph[v] = []
        graph[v].append(new_edge)

    return graph

# Get accessions from graph
def get_accessions(graph):
    return set(graph.keys())


# Build graphs of the two ppi networks
def load_ppi(ppi_files):
    graph1 = load_graph(ppi_files[0])
    graph2 = load_graph(ppi_files[1])
    return (graph1, graph2)


# Load protein sequences from fasta file
def load_seqs_helper(fasta_file):
    # Store them neatly in a dictionary
    fasta_data = {}

    for record in SeqIO.parse(fasta_file, "fasta"):
        # record.id captures the unique accession identifier
        fasta_data[record.id] = {
            "accession": record.id,
            "sequence": str(record.seq)
        }
    return fasta_data


# Load sequences for both fasta files
def load_seqs(fasta_files):
    fasta1 = load_seqs_helper(fasta_files[0])
    fasta2 = load_seqs_helper(fasta_files[1])
    return (fasta1, fasta2)


# Load the clusters
def load_clusters_helper(cluster_file):
    with open(cluster_file,"r") as f:
        clusters = json.load(f)
    return clusters


# Load the clusters for both species
def load_clusters(cluster_files):
    logger.info("%s %s", cluster_files[0], cluster_files[1])
    clusters1 = load_clusters_helper(cluster_files[0])
    clusters2 = load_clusters_helper(cluster_files[1])
    return (clusters1, clusters2)


# Get all unique accessions from clusters
def get_cluster_accessions(clusters):
    accessions = set()

    for cluster in clusters.values():
        accessions.update(cluster["members"])

    return accessions


# Identify proteins missing between clusters and network
def validate_clusters(graph, clusters):
    graph_accessions = get_accessions(graph)
    cluster_accessions = get_cluster_accessions(clusters)

    # In network but not in any cluster
    network_only = graph_accessions - cluster_accessions

    # In clusters but not in network
    cluster_only = cluster_accessions - graph_accessions

    return network_only, cluster_only


# Check for duplicate fasta ids
def validate_fasta_data(fasta_data):
    invalid = {}

    for accession, data in fasta_data.items():
        if accession != data["accession"]:
            invalid[accession] = data["accession"]

        if not data["sequence"]:
            invalid[accession] = "Missing sequence"

    return invalid


logger = logging.getLogger(__name__)

# Check for duplicate network edges
def validate_network_edges(graph):
    edges = []

    for neighbors in graph.values():
        for e in neighbors:
            # Normalize undirected edge
            normalized_edge = tuple(sorted((e.u, e.v)))
            edges.append(normalized_edge)

    counts = Counter(edges)

    duplicates = {
        edge: count
        for edge, count in counts.items()
        if count > 2
    }

    return duplicates


# Get accessions from graph
def validate_network(graph, fasta_data, clusters):
    graph_accessions = set(graph.keys())
    fasta_accessions = set(fasta_data.keys())

    # Proteins in the network without FASTA sequences
    missing_sequences = graph_accessions - fasta_accessions
    network_only, cluster_only = validate_clusters(graph, clusters)

    logger.info(f"proteins in network but not fasta file: {len(missing_sequences)}")
    logger.info(sorted(missing_sequences))
    logger.info(f"Network nodes not in clusters: {len(network_only)}")
    logger.info(f"Cluster nodes not in network: {len(cluster_only)}")

    invalid_seqs = validate_fasta_data(fasta_data)

    logger.info(f"Invalid FASTA IDs: {len(invalid_seqs)}")

    for accession, count in invalid_seqs.items():
        logger.info(f"{accession}: {count} occurrences")

    duplicate_edges_A = validate_network_edges(graph)

    logger.info(f"Duplicate network edges: {len(duplicate_edges_A)}")

    for edge, count in duplicate_edges_A.items():
        logger.info(f"{edge}: {count // 2} occurrences")


# Create NetAlign-compatible network files
def cut_net_files(network_files, output_files):
    species_A_netalign = output_files[0]
    species_B_netalign = output_files[1]

    # Remove distance columns
    pd.read_csv(network_files[0], sep="\t", header=None).iloc[:, :2].to_csv(
        species_A_netalign, sep="\t", index=False, header=False
    )
    pd.read_csv(network_files[1], sep="\t", header=None).iloc[:, :2].to_csv(
        species_B_netalign, sep="\t", index=False, header=False
    )

    return (species_A_netalign, species_B_netalign)


# Load the ISORank results
def load_isorank_results(isorank_file):
    isorank_data = pd.read_csv(isorank_file, sep="\t")

    return isorank_data


# Find all necessary files
def get_filenames(species_A_dir, species_B_dir):
    # Get fasta files
    species_A_fasta = next(iter(Path(species_A_dir).glob("*.fasta")))
    species_B_fasta = next(iter(Path(species_B_dir).glob("*.fasta")))

    # Extract species accession
    species_A_accession = "_".join(species_A_fasta.stem.split("_")[:2])
    species_B_accession = "_".join(species_B_fasta.stem.split("_")[:2])

    species_A_ppi = next(iter(Path(species_A_dir).glob("*.tsv")))
    species_B_ppi = next(iter(Path(species_B_dir).glob("*.tsv")))
    species_A_clusters = next(iter(Path(species_A_dir).glob("*.json")))
    species_B_clusters = next(iter(Path(species_B_dir).glob("*.json")))

    return (species_A_accession, species_B_accession, species_A_fasta, species_B_fasta, species_A_ppi, species_B_ppi, species_A_clusters, species_B_clusters)
