#!/bin/bash
#SBATCH --mail-user=torben.sanders@helmholtz-munich.de
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --job-name=assembly_etec_1st
#SBATCH --output=nanopore_assembly_1st.out
#SBATCH --error=nanopore_assembly_1st.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH --ntasks=1
#SBATCH -c 20
#SBATCH --mem=300G  # Adjust memory as needed
#SBATCH --time=2-23:59:59  # Adjust time limit as needed
#SBATCH --nice=10000

source $HOME/.bashrc

# Load necessary modules
conda activate canu

# Define input and output directories
input=/lustre/scratch/users/torben.sanders/adrian_prophage/nanopore_data/adrian_nanopore_1st_modified_read_names.fastq
canu_out=/lustre/scratch/users/torben.sanders/adrian_prophage/nanopore_assembly/nanopore_1st

mkdir -p $canu_out

canu -d $canu_out -p nanopore_1st genomeSize=5m useGrid=false -nanopore -raw $input
