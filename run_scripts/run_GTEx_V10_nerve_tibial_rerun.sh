#!/bin/bash

#SBATCH --time=72:00:00
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=4G
#SBATCH --job-name="plot_data_gtex_nerve_tibial"
#SBATCH --partition=amd

module load any/jdk/1.8.0_265
module load nextflow/25.10.2  # default (26.x) rejects def check_max in nextflow.config
module load any/singularity/3.7.3
module load squashfs/4.4
module load tabix

nextflow run main.nf -profile tartu_hpc \
  --studyFile /gpfs/helios/home/kerimov/alasoo_lab/plotgen/input/GTEx_V10_all/GTEx_V10_input_nerve_tibial_rerun_20261123.tsv \
  --outdir /gpfs/helios/projects/eQTLCatalogue/coverage_plots/GTEx_V10_nerve_tibial_rerun/
