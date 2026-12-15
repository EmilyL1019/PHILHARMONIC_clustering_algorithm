#!/bin/bash

BASE_DIR="/Users/emilylight/Desktop/CSResearch/PHILHARMONIC_Stuff"
FUNGI_DIR="$BASE_DIR/Fungi"
SCRIPT_DIR="$BASE_DIR/PHILHARMONIC_clustering_algorithm"
RESULTS_DIR="$SCRIPT_DIR/example_runs"
BLAST_DIR="$SCRIPT_DIR/BLAST_dbs"

# Number of cores per comparison (default: 1)
CORES=${1:-1}

if ! [[ "$CORES" =~ ^[1-9][0-9]*$ ]]; then
    echo "Error: Number of cores must be a positive integer."
    exit 1
fi

# Find species directories
species_dirs=("$FUNGI_DIR"/*/)

total=${#species_dirs[@]}
completed=0
skipped=0
failed=0

echo "Found $total fungal species."
echo "Expected comparisons: $((total * (total - 1) / 2))"

cd "$SCRIPT_DIR" || exit 1

# Run every unique pair
for ((i=0; i<total; i++)); do
    for ((j=i+1; j<total; j++)); do
        species_A="${species_dirs[$i]%/}"
        species_B="${species_dirs[$j]%/}"

        name_A=$(basename "$species_A")
        name_B=$(basename "$species_B")

        pair_name="${name_A}_vs_${name_B}"
        output_dir="$RESULTS_DIR/$pair_name"
        log_file="$output_dir/cluster.log"

        echo ""
        echo "Comparing: $name_A vs $name_B"

        # Skip if results directory already exists
        if [ -d "$output_dir" ]; then
            echo "SKIPPED: Results already exist."
            ((skipped++))
            continue
        fi

        mkdir -p "$output_dir"

        # Run comparison
        python main.py \
            "$species_A" \
            "$species_B" \
            "$output_dir" \
            "$BLAST_DIR" \
            --cores "$CORES" \
            --log-file "$log_file" \
            > "$output_dir/out.txt" 2>&1

        if [ $? -eq 0 ]; then
            echo "SUCCESS: $pair_name"
            ((completed++))
        else
            echo "FAILED: $pair_name (see $output_dir/out.txt)"
            ((failed++))
        fi

    done
done

echo ""
echo "========== SUMMARY =========="
echo "Successful: $completed"
echo "Skipped:    $skipped"
echo "Failed:     $failed"
