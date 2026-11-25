#!/bin/bash

#SBATCH --time=72:00:00
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=4G
#SBATCH --job-name="plot_data_quach"
#SBATCH --partition=amd

module load any/jdk/1.8.0_265
module load nextflow/25.10.2  # default (26.x) rejects def check_max in nextflow.config
module load any/singularity/3.7.3
module load squashfs/4.4
module load tabix

# VCF sample IDs look like EIP@XXXX; R reads them as EIP.XXXX, so turn "." back into "@".
nextflow run main.nf -profile tartu_hpc -resume \
  --studyFile /gpfs/helios/home/kerimov/alasoo_lab/plotgen/input/Quach_2016/Quach_2016_all_input.tsv \
  --vcf_sample_names_correction true \
  --vcf_samples_old_string_part '.' \
  --vcf_samples_new_string_part '@' \
  --outdir /gpfs/helios/projects/eQTLCatalogue/coverage_plots/Quach_2016_rerun/
