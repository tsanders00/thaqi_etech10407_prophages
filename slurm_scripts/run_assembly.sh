#!/bin/bash
#SBATCH --mail-user=torben.sanders@helmholtz-munich.de
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --job-name=assembly_prophage
#SBATCH --output=assembly.out
#SBATCH --error=assembly.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH --ntasks=1
#SBATCH -c 20
#SBATCH --mem=150G  # Adjust memory as needed
#SBATCH --time=2-23:59:59  # Adjust time limit as needed
#SBATCH --nice=10000

source $HOME/.bashrc

# Load necessary modules
conda activate phage_assembly

# Define input and output directories
input=$HOME/adrian_prophage/phage_assembly/fastp_out
metaspades_out=$HOME/adrian_prophage/phage_assembly/metaspades_out
checkv_out=$HOME/adrian_prophage/phage_assembly/checkv_out

# Create output directories if they do not exist

mkdir -p $metaspades_out

mkdir -p $checkv_out


# Loop through each subdirectory in the input directory
for dir in $input/L171329*; do

    if [ -d "$dir" ]; then

        echo "Processing directory: $dir"

        # Find R1 and R2 files

        r1_file=$(find "$dir" -name "*_R1.fastq" -o -name "*_1.fastq")

        r2_file=$(find "$dir" -name "*_R2.fastq" -o -name "*_2.fastq")

        if [[ -z "$r1_file" || -z "$r2_file" ]]; then

            echo "R1 or R2 file not found in $dir. Skipping..."

            continue

        fi

        # Define output file names

        base_name=$(basename "$dir")

        metaspades_output_dir="$metaspades_out/$base_name"

        mkdir -p "$metaspades_output_dir"

        # Run MetaSPAdes

        echo "Running MetaSPAdes on $r1_file and $r2_file"

        spades.py --meta -1 "$r1_file" -2 "$r2_file" -o "$metaspades_output_dir" -t 20

        # Check if MetaSPAdes was successful

        if [ $? -ne 0 ]; then

            echo "MetaSPAdes failed for $dir. Skipping CheckV."

            continue

        fi

        # Run CheckV on the assembled contigs

        contigs_file="$metaspades_output_dir/contigs.fasta"

        echo "Running CheckV on $contigs_file"

        checkv end_to_end "$contigs_file" "$checkv_out/$base_name" -t 20 -d $HOME/adrian_prophage/phage_assembly/checkv-db-v1.5 --remove_tmp

        # Check if CheckV was successful

        if [ $? -ne 0 ]; then

            echo "CheckV failed for $contigs_file."

            continue

        fi

        echo "Finished processing directory: $dir"
    fi
done

echo "All directories processed."
