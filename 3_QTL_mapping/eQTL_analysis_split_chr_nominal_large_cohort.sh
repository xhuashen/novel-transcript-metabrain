#!/bin/sh
#SBATCH -J qtl_nominal
#SBATCH -p qitinglab
#SBATCH -e qtl_nominal.erro
#SBATCH -o qtl_nominal.out
#SBATCH -N 1
#SBATCH -n 6
#SBATCH -A qitinglab-grp
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --nodelist=qiting-svr2

tensorqtl_analysis(){
    pheno=$1
    cohort=$2
    chr=$3
    source ~/.bashrc
    conda activate flair
    python3 /qitinglab/shenlongxin/metabrain/ANALYSIS_PROCESS/3_QTL_mapping/eQTL_analysis_only_nominal_large_cohort.py --phenotype "$pheno" --cohort "$cohort" --chr "$chr"
}


source ~/.bashrc
conda activate parallel
cohort=('CMC' 'ROSMAP' 'BrainGVEX')
phenotype=('Augment_GX' 'Augment_TX' 'Gencode_GX' 'Gencode_TX')
export -f tensorqtl_analysis
parallel --ungroup --jobs 6 --colsep ' ' tensorqtl_analysis ::: "${phenotype[@]}" ::: "${cohort[@]}" ::: {1..22}


