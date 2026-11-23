#!/bin/bash

#SBATCH --time=72:00:00
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=4G
#SBATCH --job-name="plot_data_blueprint_new"
#SBATCH --partition=amd

module load any/jdk/1.8.0_265
module load nextflow/25.10.2  # default (26.x) rejects def check_max in nextflow.config
module load any/singularity/3.7.3
module load squashfs/4.4
module load tabix

nextflow run main.nf -profile tartu_hpc \
  --studyFile /gpfs/helios/home/kerimov/alasoo_lab/plotgen/input/BLUEPRINT/BLUEPRINT_new_input.tsv \
  --outdir /gpfs/helios/projects/eQTLCatalogue/coverage_plots/BLUEPRINT_new/
