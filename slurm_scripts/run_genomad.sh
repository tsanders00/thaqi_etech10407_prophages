#!/bin/bash
#SBATCH --mail-user=torben.sanders@helmholtz-munich.de
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --job-name=genomad_wt
#SBATCH --output=genomad.out
#SBATCH --error=genomad.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH -c 20
#SBATCH --mem=150G  # Adjust memory as needed
#SBATCH --time=2-23:59:59  # Adjust time limit as needed
#SBATCH --nice=10000

source $HOME/.bashrc

# Load necessary modules
conda activate phage_assembly

input=/lustre/scratch/users/torben.sanders/adrian_prophage/nanopore_assembly/etec_wt_ragtag/ragtag.correct.fasta
genomad_out=/lustre/scratch/users/torben.sanders/adrian_prophage/genomad_out/wt
mkdir -p $genomad_out
genomad_db=/lustre/scratch/users/torben.sanders/eskape_vt_julia/genomad_db

genomad end-to-end --cleanup -t 20 $input $genomad_out $genomad_db
