import logging
import subprocess
from pathlib import Path

import pandas as pd
from netalign.approx_isorank.aisorank import (
    compute_adjacency,
    compute_greedy_assignment,
    compute_isorank,
    compute_pairs,
)
from threadpoolctl import threadpool_limits

logger = logging.getLogger(__name__)

# Run BLASTP to identify sequence similarities between two species
# Species A is the query; Species B is the BLAST protein database
def run_blastp(species_A_fasta, species_A_accession, species_B_fasta, species_B_accession, output_dir, blast_dir, cores=1):
    species_A_fasta = Path(species_A_fasta)
    species_B_fasta = Path(species_B_fasta)
    output_dir = Path(output_dir)

    output_dir.mkdir(parents=True, exist_ok=True)

    # Output paths
    database_path = blast_dir / f"{species_B_accession}_db"
    blast_results = output_dir / "blast_results.csv"

    # Build BLAST protein database using species B
    if not Path(f"{database_path}.pin").exists():
        logger.info("Building BLAST database for Species B...")
        subprocess.run(
            [
                "makeblastdb",
                "-in", str(species_B_fasta),
                "-dbtype", "prot",
                "-out", str(database_path)
            ],
            check=True,
            capture_output=True,
            text=True
        )

        logger.info("BLAST database created successfully.")
    else:
        logger.info("BLAST Database for Species B was found...")

    # Run BLASTP using species A as the query
    logger.info("Running BLASTP: Species A against Species B...")

    subprocess.run(
        [
            "blastp",
            "-query", str(species_A_fasta),
            "-db", str(database_path),
            "-out", str(blast_results),
            "-outfmt",
            "6 qseqid sseqid pident length qlen slen evalue bitscore",
            "-evalue", "1e-5",
            "-num_threads", str(cores)
        ],
        check=True,
        capture_output=True,
        text=True
    )

    # Add column headers to the BLAST results
    headers = [
        species_A_accession,
        species_B_accession,
        "percent_identity",
        "alignment_length",
        "query_length",
        "subject_length",
        "evalue",
        "bit_score"
    ]

    blast_data = pd.read_csv(
        blast_results,
        sep="\t",
        header=None,
        names=headers
    )

    # Use BLAST bit score as the matching score
    blast_data["matching_score"] = blast_data["bit_score"]

    # Remove the original bit_score column
    blast_data.drop(columns=["bit_score"], inplace=True)

    blast_csv = output_dir / "blast_results.csv"
    blast_data.to_csv(blast_csv, sep=",", index=False, header=True)

    logger.info("BLASTP completed successfully.")
    logger.info("BLAST results saved to %s", blast_csv)

    return blast_results


# Convert BLAST results into an RBLAST input file for IsoRank
def convert_to_rblast(blast_csv, species_A_accession, species_B_accession, rblast_output):
    blast_data = pd.read_csv(blast_csv)

    # Keep protein identifiers and sequence similarity scores
    rblast_data = blast_data[
        [species_A_accession, species_B_accession, "matching_score"]
    ].copy()

    # NetAlign expects organism accessions without assembly versions
    species_A_org = species_A_accession.split(".")[0]
    species_B_org = species_B_accession.split(".")[0]

    rblast_data.columns = [
        species_A_org,
        species_B_org,
        "score"
    ]

    rblast_data.to_csv(rblast_output, sep="\t", index=False)

    logger.info("RBLAST input saved to %s", rblast_output)
    return rblast_output


# Run isorank on the two sequences
def run_isorank(species_A_network, species_B_network, rblast_file, output_file, cores=1):
    # Load networks and RBLAST results
    net_A = pd.read_csv(species_A_network, sep="\t", header=None)
    net_B = pd.read_csv(species_B_network, sep="\t", header=None)
    rblast = pd.read_csv(rblast_file, sep="\t")

    org_A = Path(species_A_network).name.split(".")[0]
    org_B = Path(species_B_network).name.split(".")[0]

    # Build adjacency matrices
    A, nodes_A = compute_adjacency(net_A)
    B, nodes_B = compute_adjacency(net_B)

    E = compute_pairs(rblast, nodes_A, nodes_B, org_A, org_B)

    # Calculate IsoRank similarity scores
    R = compute_isorank(
        A, B, E,
        alpha=0.6,
        maxiter=1
    )[-1]

    # Get one-to-one protein mappings
    pairs = compute_greedy_assignment(R, 1000)

    # Map internal indices back to protein identifiers
    rnA = {v: k for k, v in nodes_A.items()}
    rnB = {v: k for k, v in nodes_B.items()}

    # Save protein mappings and IsoRank scores
    results = pd.DataFrame([
        {
            "species_A_id": rnA[index_A],
            "species_B_id": rnB[index_B],
            "isorank_score": float(R[index_A, index_B])
        }
        for index_A, index_B in pairs
    ])

    results.to_csv(output_file, sep="\t", index=False)

    logger.info("IsoRank completed successfully.")
    logger.info("IsoRank results saved to %s", output_file)

    return output_file
