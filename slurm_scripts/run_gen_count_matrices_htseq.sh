#!/bin/bash
#SBATCH --mail-user=torben.sanders@helmholtz-munich.de
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --job-name=gen_count_matrices_htseq
#SBATCH --output=gen_count_matrices_htseq.out
#SBATCH --error=gen_count_matrices_htseq.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH --ntasks=1
#SBATCH -c 20
#SBATCH --mem-per-cpu=2500  # Adjust memory as needed
#SBATCH --time=2-23:59:59  # Adjust time limit as needed
#SBATCH --nice=10000

source $HOME/.bashrc

# Load necessary modules
conda activate htseq

# Define the org names
org_names=("etec_h10407" "etp29" "etp86" "etp128" "etp213" "etp284" "etp295" "etp468" "etp507")

# Loop through each org name

for org_name in "${org_names[@]}"; do

    # Define file paths

    gff_file="$HOME/adrian_prophage/references/gff/${org_name}.gff"

    org_mappings_dir="$HOME/adrian_prophage/mappings/${org_name}"

    output_dir="$HOME/adrian_prophage/count_matrices_htseq/${org_name}"

    mkdir -p "$output_dir"


    # Create an array to hold bam file paths

    bam_files=()


    # Loop through each sample directory to get bam file paths

    for sample_dir in "$org_mappings_dir"/*; do

        if [ -d "$sample_dir" ]; then

            # Find all .bam files in the sample directory

            for bam_file in "$sample_dir"/*.bam; do

                if [ -f "$bam_file" ]; then

                    bam_files+=("$bam_file")

                fi

            done

        fi

    done


    # Run htseq-counts

    htseq-count -t CDS -r name -i ID -f bam -c "$output_dir/${org_name}_counts.tsv" "${bam_files[@]}" "$gff_file"

done
