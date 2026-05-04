#!/bin/bash
#SBATCH -J QC_Rocky
#SBATCH -p general
#SBATCH -o QC_Rocky_%j.txt
#SBATCH -e QC_Rocky_%j.err
#SBATCH --mail-type=fail
#SBATCH --mail-user=huanshan@iu.edu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=10GB
#SBATCH --time=01:00:00

cd /N/project/Joint_gene_gene_effect/FGRF_app/Data

module load plink/2.0

s=/geode2/home/u030/huanshan/Carbonate/manyan/GbyG/Rochy_application/Rocky/aim1aim2.ACGT.final
out=/N/project/Joint_gene_gene_effect/FGRF_app/Data/QC_Rocky

plink2 --bfile $s --exclude snps_exclude.txt --remove individuals_exclude.txt --geno 0.05 --keep-allele-order --make-bed --out $out

chmod +x ./QC_Rocky.sh
./QC_Rocky.sh
