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
args = parser.parse_args()

phenotype = args.phenotype
cohort = args.cohort
chr = args.chr

# --- define paths ---
plink_prefix_path = f'/qitinglab/shenlongxin/metabrain/{cohort}/{cohort}_hg38_genotype_plink/hg38_genotype_plink_chr{chr}'
expression_bed = f'/qitinglab/shenlongxin/metabrain/peer_for_large_cohort/phenotype_bed/bychr/{cohort}_{phenotype}_chr{chr}.bed'
covariates_file = f'/qitinglab/shenlongxin/metabrain/peer_for_large_cohort/genotype_known_peer_cov/{cohort}_{phenotype}_cov.txt'
prefix = f'/qitinglab/shenlongxin/metabrain/QTLtools_result/larger_cohort_nominal_result/{cohort}_{phenotype}'

# --- check if phenotype bed file exists ---
if os.path.exists(expression_bed):
    # --- load phenotypes and covariates ---
    phenotype_df, phenotype_pos_df = tensorqtl.read_phenotype_bed(expression_bed)
    covariates_df = pd.read_csv(covariates_file, sep='\t', index_col=0).T

    # --- load genotypes ---
    pr = genotypeio.PlinkReader(plink_prefix_path)
    genotype_df = pr.load_genotypes()
    variant_df = pr.bim.set_index('snp')[['chrom', 'pos']]

    # --- cis-QTL: nominal p-values ---
    cis_nominal_file = prefix + "_nominal.csv"
    if not os.path.exists(cis_nominal_file):
        cis.map_nominal(genotype_df, variant_df, phenotype_df, phenotype_pos_df, prefix, covariates_df=covariates_df)
    else:
        print(f"Nominal cis-QTL file exists: {cis_nominal_file}, skipping...")
else:
    print(f"Phenotype bed file does not exist: {expression_bed}, skipping...")




