#!/bin/bash
#SBATCH --job-name=run_mappings
#SBATCH --output=mappings.out
#SBATCH --error=mappings.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH --ntasks=1
#SBATCH -c 20
#SBATCH --mem-per-cpu=5000  # Adjust memory as needed
#SBATCH --time=2-23:59:59  # Adjust time limit as needed
#SBATCH --nice=10000

source $HOME/.bashrc

# Load necessary modules
conda activate adrian_prophage

# Define the organization names

org_names=("etec_h10407" "etp29" "etp86" "etp128")


# Loop through each org name

for org_name in "${org_names[@]}"; do

    # Start timer

    start_time=$(date +%s)

    # Define the bowtie index path

    bowtie_index="$HOME/adrian_prophage/references/index/$org_name/$org_name"


    # Loop through each sample directory

    for sample_dir in "$HOME/adrian_prophage/fastp_out"/*; do

        # Find R1 and R2 files

        R1_file=$(find "$sample_dir" -name "*_R1.fastq" -print -quit)

        R2_file=$(find "$sample_dir" -name "*_R2.fastq" -print -quit)


        # Check if both R1 and R2 files were found

        if [[ -z "$R1_file" || -z "$R2_file" ]]; then

            echo "Warning: R1 or R2 file not found in $sample_dir for $org_name"

            continue

        fi

        # Create output directory for mapping results

        output_dir="$HOME/adrian_prophage/mappings/$org_name/$(basename "$sample_dir")"

        mkdir -p "$output_dir"


        # Run mapping using bowtie2

        bowtie2 -x "$bowtie_index" -1 "$R1_file" -2 "$R2_file" -p 20 -S "$output_dir/mapping_results.sam"


        # Optional: Print a message indicating completion for the sample

        echo "Mapping completed for $org_name in sample directory $(basename "$sample_dir")"

    done

    # End timer

    end_time=$(date +%s)

    duration=$((end_time - start_time))


    # Convert duration to hours, minutes, and seconds

    hours=$((duration / 3600))

    minutes=$(( (duration % 3600) / 60 ))

    seconds=$((duration % 60))


    # Print the duration for the current organization

    echo "Total time taken for $org_name: ${hours}h ${minutes}m ${seconds}s"

done
