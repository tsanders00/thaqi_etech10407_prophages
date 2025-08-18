#!/bin/bash
#SBATCH --job-name=fastp_prophage
#SBATCH --output=fastp.out
#SBATCH --error=fastp.err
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

# Define input and output directories

INPUT_DIR="/project/genomics/tosa/prophage_A_Thaqi"

OUTPUT_DIR="$HOME/adrian_prophage/fastp_out"


# Create output directory if it doesn't exist

mkdir -p "$OUTPUT_DIR"


# Iterate over paired-end read files

for R1 in "$INPUT_DIR"/*_R1.fastq.gz; do

    # Define the corresponding R2 file

    R2="${R1/_R1/_R2}"


    # Check if the R2 file exists

    if [[ -f "$R2" ]]; then

        # Extract the base name for output directory

        BASE_NAME=$(basename "$R1" _R1.fastq.gz)
        OUTPUT_SUBDIR="$OUTPUT_DIR/$BASE_NAME"


        # Create output subdirectory

        mkdir -p "$OUTPUT_SUBDIR"


        # Run fastp

        fastp -i "$R1" -I "$R2" -o "$OUTPUT_SUBDIR/${BASE_NAME}_R1.fasta" -O "$OUTPUT_SUBDIR/${BASE_NAME}_R2.fasta" -h "$OUTPUT_SUBDIR/${BASE_NAME}_fastp.html" -j "$OUTPUT_SUBDIR/${BASE_NAME}_fastp.json" -z 4 -n 10 -l 60 -5 -3 -W 8 -M 20 -c -g -x -w 10

        echo "Processed $R1 and $R2"

    else

        echo "Warning: Corresponding R2 file for $R1 not found."

    fi

done
