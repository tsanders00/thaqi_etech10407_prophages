#!/bin/bash
#SBATCH --job-name=sort_bam
#SBATCH --output=sort_bam.out
#SBATCH --error=sort_bam.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH --ntasks=1
#SBATCH -c 10
#SBATCH --mem-per-cpu=5000  # Adjust memory as needed
#SBATCH --time=24:00:00  # Adjust time limit as needed
#SBATCH --nice=10000

source $HOME/.bashrc

# Load necessary modules
conda activate adrian_prophage

# Define the main directory containing subdirectories

MAIN_DIR="$HOME/adrian_prophage/mappings"


# Iterate over all subdirectories and SAM files

find "$MAIN_DIR" -type f -name "*.sam" | while read -r sam_file; do

    # Get the directory of the SAM file

    dir_name=$(dirname "$sam_file")

    # Get the base name of the SAM file (without extension)

    base_name=$(basename "$sam_file" .sam)

    # Define the output BAM file name

    bam_file="${dir_name}/${base_name}_sorted.bam"

    # Sort the SAM file and convert to BAM

    samtools sort -@ 10 -n -o "$bam_file" "$sam_file"

    # Optional: Print a message indicating completion

    echo "Sorted $sam_file to $bam_file"

done
