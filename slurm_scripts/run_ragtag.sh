#!/bin/bash
#SBATCH --mail-user=torben.sanders@helmholtz-munich.de
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --job-name=ragtag_etec_wt
#SBATCH --output=correction_assembly_wt.out
#SBATCH --error=correction_assembly_wt.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH --ntasks=1
#SBATCH -c 30
#SBATCH --mem=300G  # Adjust memory as needed
#SBATCH --time=2-23:59:59  # Adjust time limit as needed
#SBATCH --nice=10000

source $HOME/.bashrc

# Load necessary modules
conda activate ragtag

# Define input and output directories
reference=/lustre/scratch/users/torben.sanders/adrian_prophage/references/fasta/etec_h10407.fasta
assembly=/lustre/scratch/users/torben.sanders/adrian_prophage/nanopore_assembly/etec_wt.fna
gff=/lustre/scratch/users/torben.sanders/adrian_prophage/references/gff/etec_h10407.gff
output=/lustre/scratch/users/torben.sanders/adrian_prophage/nanopore_assembly/etec_wt_ragtag
mkdir -p $output

ragtag.py correct $reference $assembly -o $output -t 30 --gff $gff
