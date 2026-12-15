import argparse
import logging
from pathlib import Path

import align_network
import connectivity_metrics
import data_loading
import map_clusters
import subgraph_extraction

logger = logging.getLogger(__name__)


def arg_parser():
    parser = argparse.ArgumentParser(
        description="Compare protein-protein interaction networks."
    )

    parser.add_argument("species_A_dir", help="Species A input directory")
    parser.add_argument("species_B_dir", help="Species B input directory")
    parser.add_argument("output_dir", help="Output directory")
    parser.add_argument(
        "--log-file",
        help="Path to the log file",
        default=None
    )
    parser.add_argument(
        "--cores",
        type=int,
        default=1,
        help="Number of CPU cores to use (default: 1)"
    )

    return parser.parse_args()


def configure_logging(log_file=None):
    handlers: list[logging.Handler] = [
            logging.StreamHandler()
        ]

    if log_file:
        log_path = Path(log_file)
        log_path.parent.mkdir(parents=True, exist_ok=True)
        handlers.append(logging.FileHandler(log_path, mode="w"))

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        handlers=handlers,
        force=True
    )

def main():
    # Parse arguments for directories
    args = arg_parser()

    configure_logging(args.log_file)
    logger = logging.getLogger(__name__)

    if args.cores < 1:
        raise ValueError("Number of cores must be at least 1")

    cores = args.cores

    species_A_dir = args.species_A_dir
    species_B_dir = args.species_B_dir
    output_dir = Path(args.output_dir)

    (species_A_accession, species_B_accession, species_A_fasta, species_B_fasta, species_A_ppi, species_B_ppi, species_A_clusters, species_B_clusters) = data_loading.get_filenames(species_A_dir, species_B_dir)

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    logger.info("Loading PPI networks...")
    species_A_graph, species_B_graph = data_loading.load_ppi([species_A_ppi, species_B_ppi])

    logger.info("Loading protein sequences...")
    species_A_proteins, species_B_proteins = data_loading.load_seqs([species_A_fasta, species_B_fasta])

    logger.info("Loading clusters...")
    species_A_clusters, species_B_clusters = data_loading.load_clusters([species_A_clusters, species_B_clusters])
    logger.info("Cluster A: %d", len(species_A_clusters))

    # Validate all data
    logger.info("Validating Species 1...")
    data_loading.validate_network(species_A_graph, species_A_proteins, species_A_clusters)

    logger.info("Validating Species 2...")
    data_loading.validate_network(species_B_graph, species_B_proteins, species_B_clusters)
    logger.info("Data validation complete.")

    # Complete network Alignment
    # Run BLASTP
    blast_results = align_network.run_blastp(species_A_fasta, species_A_accession, species_B_fasta, species_B_accession, output_dir, cores)

    # Convert BLAST results to RBLAST format
    rblast_file = output_dir / "rblast.tsv"
    align_network.convert_to_rblast(blast_results, species_A_accession, species_B_accession, rblast_file)

    # Convert network files to be compatible with IsoRank
    species_A_net = output_dir / f"{species_A_accession}_net.tsv"
    species_B_net = output_dir / f"{species_B_accession}_net.tsv"
    (species_A_net, species_B_net) = data_loading.cut_net_files([species_A_ppi, species_B_ppi], [species_A_net, species_B_net])

    # Run IsoRank
    logger.info("Running IsoRank...")
    isorank_output = output_dir / "isorank_results.tsv"
    align_network.run_isorank(species_A_net, species_B_net, rblast_file, isorank_output, cores)

    # Delete the unnecessary files from the output directory
    for file in output_dir.glob("*_db.*"):
        file.unlink()

    # Colloct the data from running IsoRank
    isorank_data = data_loading.load_isorank_results(isorank_output)

    # Map Species A clusters to Species B
    logger.info("Mapping clusters between species...")
    mapped_output_file = output_dir / "mapped.csv"
    unmapped_output_file = output_dir / "unmapped.csv"

    # Create a dictionarythat associates each Species A protein with its corresponding Species B protein.
    map_clusters.mapping_cluster_results(species_A_clusters, isorank_data, mapped_output_file, unmapped_output_file)
    subgraph_extraction.create_subgraph(species_A_graph,species_B_graph, mapped_output_file, output_dir)

    logger.info("Calculating connectivity metrics...")
    subgraphs_dir = output_dir / "subgraphs"
    connectivity_results = []

    for species_A_file in subgraphs_dir.glob("*_species_A.graphml"):
        # Calculate metrics
        species_A_cluster_id = species_A_file.stem.replace("_species_A", "")
        species_B_file = (subgraphs_dir / f"{species_A_cluster_id}_species_B.graphml")


        # Load subgraphs
        species_A_subgraph = subgraph_extraction.load_graph(species_A_file)
        species_B_subgraph = subgraph_extraction.load_graph(species_B_file)
        if species_A_subgraph is None or species_B_graph is None:
            logger.warning("Could not load subgraphs for cluster %s.", species_A_cluster_id)
            continue

        # Load protein correspondences for this cluster
        protein_mapping = map_clusters.load_node_mapping(isorank_output, list(species_A_subgraph.nodes()), species_A_cluster_id)

        # Map Species B nodes to Species A IDs
        mapped_species_B = map_clusters.map_species_B_nodes(species_B_subgraph, protein_mapping)

        # Identify corresponding Species B cluster
        species_B_cluster_id, cluster_overlap = map_clusters.find_species_B_cluster(species_A_cluster_id, species_A_clusters, species_B_clusters, isorank_data)
        logger.info("Species A cluster %s maps to Species B cluster %s (%s proteins)", species_A_cluster_id, species_B_cluster_id, cluster_overlap)

        # Collect metrics on clusters
        print(f"Species A subgraph type: {type(species_A_subgraph)}")
        species_A_sequences = connectivity_metrics.load_sequences(species_A_fasta)
        species_B_sequences = connectivity_metrics.load_sequences(species_B_fasta)
        metrics = connectivity_metrics.calculate_connectivity_metrics(species_A_accession, species_A_cluster_id, species_A_sequences, species_A_subgraph, species_B_accession, species_B_sequences, species_B_subgraph, mapped_species_B, output_dir)
        if metrics:
            connectivity_results.append(metrics)

    # Save connectivy results
    connectivity_metrics.write_connectivity_metrics(connectivity_results, output_dir / "connectivity_metrics.csv")
    logger.info("Connectivity metrics calculation complete.")

    connectivity_metrics.summarize_connectivity_metrics(connectivity_results, output_dir / "summary")
    logger.info("Connectivity metrics summary complete.")

if __name__ == "__main__":
    main()
