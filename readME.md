# PHILHARMONIC Clustering Algorithm

## Goal

Compare two species using their clusters by comparing the connectivity of their graphs.

## Input

- Species A directory containing:
  - Protein sequences (fasta)
  - PPI (network.tsv)
  - Clusters (json)
- Species B directory containing:
  - Protein sequences (fasta)
  - PPI (network.tsv)
  - Clusters (json)
- Output directory
- (Optional) Log file name

## Running the Algorithm

```bash
python main.py {species_1_dir} {species_2_dir} {output_dir} --log-file {log_filepath}
```

## Summary of Process

### 1. Data_loading

Loads sequences of each fasta into corresponding sequence arrays as tuples containing both the accession and sequence, checking for duplicate/invalid sequences.

Load each network as a graph and load clusters using python’s JSON module. Validate each graph by normalizing edges and checking for duplicate edges.

It also identifies proteins missing between clusters and networks.

It also handles cutting network files for IsoRank to run as well as loads the data output from IsoRank.

### 2. Align_network

Sets up files and runs IsoRank.

Builds a blast database for Species B and queries Species A against it. Returns BLAST results in the file `blast_results.csv`, including columns:

- `{Species_1_accession}:` Species 1's protein accession
- `{Species_2_accession}:` Species 2's protein accession
- `percent_identity`: The percentage of exact matches (identical nucleotides for DNA/RNA or identical amino acids for proteins) out of the total length of the aligned
- `alignment_length`: The length of the BLAST alignment
- `query_length`: The length of Blast's query sequence
- `subject_length`: The total number of bases (nucleotides) or amino acids in the target/database sequence
- `evalue`: The number of random database alignments you expect to find by chance with a score equal to or better than a given match
- `matching_score`: The quality and statistical significance of a local sequence alignment

Uses the blast output to build the rblast file that it then used to run IsoRank. It outputs IsoRank’s results to a tsv file.

**Output:** `isorank_results.tsv` (`blast_results.tsv`, `rblast.tsv`)

### 3. Map_clusters

Maps proteins using the IsoRank data and iterates through each cluster to find any protein within the cluster that was mapped.

The IsoRank created pairs of proteins (one from each species) that are the strongest match. Using these pairs, this script goes through each cluster, each protein of each cluster to determine whether or not the given protein can be matched.

It creates two csv files; one for mapped and the other for unmapped protein.

`mapped.csv` includes:

- `cluster_id`: Original cluster identifier species A
- `species_A_proteins`: Protein identifiers belonging to the original cluster in species A.
- `species_B_proteins`: Mapped protein identifiers belonging to the corresponding cluster in species B.
- `species_A_size`: Number of proteins in the original species A cluster.
- `species_B_size`: Number of successfully mapped proteins in species B.
- `mapped_count`: Number of proteins successfully mapped from species A to species B.
- `unmapped_species_A`: Species A proteins without a corresponding protein in species B.
- `mapping_coverage`: Percentage of species A cluster proteins successfully mapped to species B

`unmapped_clusters.csv` includes:

- `cluster_id`: Original cluster identifier species A
- `unmapped_protein_count`: Number of proteins in species A that were not mapped
- `unmapped_protein`: List of proteins in species A that were not mapped

**Output:** `mapped.csv` & `unmapped.csv`

### 4. Subgraph_extraction

Extracts all subgraphs from each cluster and saves them into a directory. It also collects data from the subgraphs to insert it into a csv file.

It builds a networkx graph for both species. Within every mapped cluster, it collects the proteins within each species using the data from the above step. Using the network graph and the list of proteins, it extracts the induced subgraph based on proteins found in both the species’ graph and mapped clusters. It saves and collects statistics on each cluster (2 subgraphs).

`subgraph_summary.tsv`:

- `cluster_id`: Original cluster identifier.
- `species_A_nodes`: Number of nodes in the extracted species A subgraph.
- `species_A_edges`: Number of edges in the extracted species A subgraph.
- `species_B_nodes`: Number of nodes in the extracted species B subgraph.
- `species_B_edges`: Number of edges in the extracted species B subgraph.
- `species_A_missing`: Number of requested species A proteins absent from the network.
- `species_B_missing`: Number of mapped species B proteins absent from the network.
- `mapping_coverage`: Percentage of original cluster proteins successfully mapped.

**Output:** `subgraphs/` directory & `subgraph_summary.csv`

### 5. connectivity_metrics.py

Calculates and organizes statistics per cluster into one final csv file. It uses the cluster_id to identify the run then uses the pair of subgraphs to calculate the statistics.

The statistics include:

`connectivity_metrics.tsv`:

- `cluster_id`: The original cluster identifier.
- `species_A_nodes`: The number of comparable proteins in the species A subgraph.
- `species_B_nodes`: The number of comparable proteins in the species B subgraph.
- `species_A_edges`: The total number of interactions in the species A subgraph.
- `species_B_edges`: The total number of interactions in the species B subgraph.
- `shared_edges`: The number of interactions present in both subgraphs.
- `edge_preservation`: The ratio of the number of shared edges to the number of edges in species A's subgraph
- `Precision`: The ratio of the number of shared edges to the number of edges in species B's subgraph `F1 score`: The ratio of the number of correctly preserved edges to the edges contained only one of the species
- `Jaccard_similarity`: The ratio of the number of shared edges to the number of edges in exactly one of the species
- `edge_density_A`: Fraction of possible interactions present in species A.
- `edge_density_B`: Fraction of possible interactions present in species B.
- `mapping_coverage`: Percentage of original species A cluster proteins successfully mapped to species B.
- `MASH_distance`: Estimate genetic distances between whole genomes using the MinHash dimensionality-reduction technique.

**Output:** `connectivity_metrics.csv`
