import pandas as pd
import tensorqtl
import torch
from tensorqtl import pgen, cis, trans, post, genotypeio
import argparse
import os

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
print(f"torch: {torch.__version__} (CUDA {torch.version.cuda}), device: {device}")
print(f"pandas: {pd.__version__}")

# --- set command line parameters ---
parser = argparse.ArgumentParser(description="Run eQTL analysis")
parser.add_argument("--phenotype", required=True, help="Phenotype name, e.g., Gencode_TX")
parser.add_argument("--cohort", required=True, help="Cohort name, e.g., ROSMAP")
parser.add_argument("--chr", required=True, help="Chromosome name, e.g., 1,2,3...")
parser.add_argument("--do_permutation", action="store_true", help="Whether to run permutation analysis")
args = parser.parse_args()

phenotype = args.phenotype
cohort = args.cohort
chr = args.chr
do_permutation = args.do_permutation

# --- define paths ---
plink_prefix_path = f'/qitinglab/shenlongxin/metabrain/{cohort}/{cohort}_hg38_genotype_plink/hg38_genotype_plink_chr{chr}'
expression_bed = f'/qitinglab/shenlongxin/metabrain/{cohort}/tensorqtl/input/phenotype/by_chr/{phenotype}_for_eqtl_chr{chr}.bed'
covariates_file = f'/qitinglab/shenlongxin/metabrain/{cohort}/tensorqtl/input/{cohort}_top5_pca.txt'
prefix = f'/qitinglab/shenlongxin/metabrain/QTLtools_result/permutation_result/{cohort}_{phenotype}_{chr}'

# --- load phenotypes and covariates ---
phenotype_df, phenotype_pos_df = tensorqtl.read_phenotype_bed(expression_bed)
covariates_df = pd.read_csv(covariates_file, sep='\t', index_col=0).T

# --- load genotypes ---
pr = genotypeio.PlinkReader(plink_prefix_path)
genotype_df = pr.load_genotypes()
variant_df = pr.bim.set_index('snp')[['chrom', 'pos']]

# --- cis-QTL: permutation / empirical p-values ---
if do_permutation:
    cis_perm_file = prefix + "_permutation.csv"
    cis_q_file = prefix + "_permutation_with_q.csv"
    if not os.path.exists(cis_perm_file):
        cis_df = cis.map_cis(genotype_df, variant_df, phenotype_df, phenotype_pos_df, covariates_df=covariates_df)
        cis_df.to_csv(cis_perm_file)
    else:
        print(f"Permutation cis-QTL file exists: {cis_perm_file}, loading...")
        cis_df = pd.read_csv(cis_perm_file, index_col=0)

    if not os.path.exists(cis_q_file):
        post.calculate_qvalues(cis_df, fdr=0.05, qvalue_lambda=0.85)
        cis_df.to_csv(cis_q_file)
    else:
        print(f"Q-value file exists: {cis_q_file}, skipping...")
else:
    print("Skipping permutation and q-value calculation.")



