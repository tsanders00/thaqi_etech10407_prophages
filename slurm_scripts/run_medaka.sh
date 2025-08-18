#!/bin/bash
#SBATCH --mail-user=torben.sanders@helmholtz-munich.de
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --job-name=medaka_nanopore_1st
#SBATCH --output=medaka_nanopore_1st.out
#SBATCH --error=medaka_nanopore_1st.err
#SBATCH -p gpu_p
#SBATCH --qos gpu_long
#SBATCH --gres=gpu:1
#SBATCH -C a100_80gb
#SBATCH --ntasks=1
#SBATCH -c 20
#SBATCH --mem=150G  # Adjust memory as needed
#SBATCH --time=2-23:59:59  # Adjust time limit as needed
#SBATCH --nice=10000

source $HOME/.bashrc

# Load necessary modules
conda activate medaka

# define data paths
reads=/lustre/scratch/users/torben.sanders/adrian_prophage/nanopore_data/adrian_nanopore_1st.fastq
reference=/lustre/scratch/users/torben.sanders/adrian_prophage/nanopore_assembly/etec_wt_ragtag/ragtag.correct.fasta
output_dir=/lustre/scratch/users/torben.sanders/adrian_prophage/medaka_out/nanopore_1st

mkdir -p $output_dir

medaka_variant -i $reads -r $reference -o $output_dir -t 20 -s
