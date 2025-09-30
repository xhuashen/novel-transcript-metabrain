#!/bin/sh
#SBATCH -J qtl_permutaion
#SBATCH -p qitinglab
#SBATCH -e qtl_permutation.erro
#SBATCH -o eqtl_permutation.out
#SBATCH -N 1
#SBATCH -n 50
#SBATCH -A qitinglab-grp
#SBATCH --cpus-per-task=8
#SBATCH --mem=400G
#SBATCH --nodelist=qiting-svr1

cd /qitinglab/shenlongxin/metabrain/script

tensorqtl_analysis(){
    pheno=$1
    cohort=$2
    chr=$3
    source ~/.bashrc
    conda activate flair
    python3 /qitinglab/shenlongxin/metabrain/script/eQTL_analysis_only_permutation.py --phenotype "$pheno" --cohort "$cohort" --chr "$chr" --do_permutation
}

source ~/.bashrc
conda activate parallel
export -f tensorqtl_analysis
# 并行执行
parallel --ungroup --jobs 50 --colsep ' ' tensorqtl_analysis {2} {1} {3} :::: /qitinglab/shenlongxin/metabrain/eqtl_task.txt


