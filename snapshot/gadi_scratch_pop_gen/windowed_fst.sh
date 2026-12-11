#!/bin/bash
#PBS -N fst_3pops
#PBS -l mem=16GB
#PBS -l ncpus=2
#PBS -l walltime=01:30:00
#PBS -l storage=gdata/xe2+scratch/xe2
#PBS -q normal

export PATH=$HOME/bin:$PATH
cd /scratch/xe2/eh4663/pop_gen/

POP_NIPH="Eucalyptus_pauciflora_subsp_niphophila_samples.txt"
POP_PAUC="Eucalyptus_pauciflora_subsp_pauciflora_samples.txt"
POP_STEL="Eucalyptus_stellulata_samples.txt"

# Run 1: Niphophila vs. Pauciflora
vcftools --gzvcf snowgum_filtered.vcf.gz \
  --weir-fst-pop $POP_NIPH \
  --weir-fst-pop $POP_PAUC \
  --fst-window-size 50000 \
  --fst-window-step 10000 \
  --out fst_niph_vs_pauc_50kb

# Run 2: Niphophila vs. Stellulata
vcftools --gzvcf snowgum_filtered.vcf.gz \
  --weir-fst-pop $POP_NIPH \
  --weir-fst-pop $POP_STEL \
  --fst-window-size 50000 \
  --fst-window-step 10000 \
  --out fst_niph_vs_stel_50kb

# Run 3: Pauciflora vs. Stellulata
vcftools --gzvcf snowgum_filtered.vcf.gz \
  --weir-fst-pop $POP_PAUC \
  --weir-fst-pop $POP_STEL \
  --fst-window-size 50000 \
  --fst-window-step 10000 \
  --out fst_pauc_vs_stel_50kb