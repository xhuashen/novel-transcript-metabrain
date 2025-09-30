#!/bin/sh
#SBATCH -J genotype_pca
#SBATCH -N 1
#SBATCH -n 1  # 总CPU核心数（10任务×6线程）
#SBATCH --cpus-per-task=16
#SBATCH -p qitinglab
#SBATCH -e genotype_pca.error
#SBATCH -o genotype_pca.out
#SBATCH -A qitinglab-grp
#SBATCH --mem=50G
#SBATCH --nodelist=qiting-svr1

PLINK=/qitinglab/software/plink
#cohort=('ROSMAP' 'Mayo' 'CMC' 'BrainGVEX' 'HBCC' 'LIBD' 'MSBB')
cohort=('BM10' 'BM22' 'BM36' 'BM44')
for c in ${cohort[@]}
do
    cd /qitinglab/shenlongxin/metabrain/${c}/${c}_hg38_genotype_plink
    ls hg38_genotype_plink_chr{2..22}.bed | sort -V \
    | sed 's/\.bed//' \
    > merge_list.txt

    $PLINK --bfile hg38_genotype_plink_chr1 \
      --merge-list merge_list.txt \
      --make-bed \
      --out hg38_genotype_plink_merged

    $PLINK --bfile hg38_genotype_plink_merged --freq --out hg38_genotype_plink_merged_qc

    $PLINK --bfile hg38_genotype_plink_merged \
      --indep-pairwise 50 5 0.2 \
      --out merge_pruned_data

    $PLINK --bfile hg38_genotype_plink_merged \
      --extract merge_pruned_data.prune.in \
      --make-bed \
      --out hg38_genotype_pruned

    $PLINK --bfile hg38_genotype_pruned \
      --pca 10 \
      --out hg38_genotype_pca
done