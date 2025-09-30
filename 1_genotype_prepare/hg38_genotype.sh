#!/bin/sh
#SBATCH -J genotype
#SBATCH -N 1
#SBATCH -n 1  # 总CPU核心数（10任务×6线程）
#SBATCH --cpus-per-task=16
#SBATCH -p qitinglab
#SBATCH -e genotype.error
#SBATCH -o genotype.out
#SBATCH -A qitinglab-grp
#SBATCH --mem=50G
#SBATCH --nodelist=qiting-svr1


dbSNP=/qitinglab/sharedata/SNP_panel/dbSNP_hg38.vcf.gz
plink=/home/linfeng/biosoft/plink


## obtain the rsid for each chromosome in hg38
extract_hg38_rsid(){

    chr=$1
    cohort=$2
    plink_prefix=$3  
    hg38_rsid_folder=/qitinglab/shenlongxin/metabrain/${cohort}/${cohort}_hg38_rsid
    hg19_rsid_folder=/qitinglab/shenlongxin/metabrain/${cohort}/${cohort}_hg19_rsid
    hg19_plink_folder=/qitinglab/sharedata/BrainMeta_Augment/${cohort}/genotype/${plink_prefix}

    awk '{print $2}' "${hg19_plink_folder}${chr}.bim" > $hg19_rsid_folder/chr${chr}_rsID.txt

    source ~/.bashrc
    conda activate flair

    infile="${hg19_rsid_folder}/chr${chr}_rsID.txt"
    outfile="${hg38_rsid_folder}/chr${chr}_rsID_hg38.txt"
    # 用 bcftools 根据 rsID 列表过滤，并提取 CHR/POS/REF/ALT
    bcftools view -i "ID=@${infile}" -Ov "${dbSNP}" \
      | bcftools query -f '%CHROM\t%POS\t%ID\t%ALT\t%REF\n' \
      > "${outfile}"
    conda deactivate
}


## make the ROSMAP hg38 genotype plink file 
make_HG38_genotype_for_HG19(){
  chr=$1
  cohort=$2
  plink_prefix=$3

  hg19_plink_folder=/qitinglab/sharedata/BrainMeta_Augment/${cohort}/genotype/${plink_prefix}

  #hg38_plink_bim_folder=/qitinglab/shenlongxin/metabrain/${cohort}/${cohort}_hg38_bim

  hg38_plink_folder=/qitinglab/shenlongxin/metabrain/${cohort}/${cohort}_hg38_genotype_plink

  temp=/qitinglab/shenlongxin/metabrain/${cohort}/${cohort}_hg38_genotype_plink/temp  ## store the hg38 rsID for each chromosome
  #awk '{print $2}' "${hg38_plink_bim_folder}/hg38_chr${chr}.bim" > $temp/chr${chr}_rsID.txt
  $plink -bfile ${hg19_plink_folder}${chr} \
      --extract $temp/chr${chr}_rsID.txt \
      --make-bed \
      --out $hg38_plink_folder/hg38_genotype_plink_chr${chr}
}



# source ~/.bashrc
# conda activate parallel
# export -f extract_hg38_rsid
# export hg19_rsid_folder dbSNP hg38_rsid_folder plink 
# export -f make_HG38_genotype_for_HG19

# parallel -j 10 extract_hg38_rsid ::: {1..22} ::: MSBB LIBD Mayo HBCC :::+ MSBB_WGS_EUR_maf_mind_geno_hwe_chr LIBD_EUR_chr Mayo_unR_EUR_maf01_mind95_geno95_hwe_keep_rnaseq_sample_chr HBCC_EUR_maf_mind_geno_hwe_chr

# parallel -j 10 make_HG38_genotype_for_HG19 ::: {1..22} ::: MSBB LIBD Mayo HBCC :::+ MSBB_WGS_EUR_maf_mind_geno_hwe_chr LIBD_EUR_chr Mayo_unR_EUR_maf01_mind95_geno95_hwe_keep_rnaseq_sample_chr HBCC_EUR_maf_mind_geno_hwe_chr

########## extract BM cohort genotype form MSBB genotype ######### 
cohorts=('BM10' 'BM22' 'BM36' 'BM44')
MSBB_genotype='/qitinglab/shenlongxin/metabrain/MSBB/MSBB_hg38_genotype_plink/hg38_genotype_plink_chr'
sample_list='/qitinglab/shenlongxin/metabrain/MSBB'
for cohort in "${cohorts[@]}"
do
for chr in {1..22}
do
out_dir=/qitinglab/shenlongxin/metabrain/${cohort}/${cohort}_hg38_genotype_plink
${plink} --bfile ${MSBB_genotype}${chr} --keep ${sample_list}/${cohort}_samples.txt \
--make-bed --out ${out_dir}/hg38_genotype_plink_chr${chr}
done
done