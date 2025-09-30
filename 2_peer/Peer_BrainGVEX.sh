#!/bin/sh
#SBATCH -J BrainGVEX
#SBATCH -N 1
#SBATCH -n 4
#SBATCH --cpus-per-task=4
#SBATCH -p qitinglab
#SBATCH -e BrainGVEX.error
#SBATCH -o BrainGVEX.out 
#SBATCH -A qitinglab-grp
#SBATCH --mem=40G
#SBATCH --nodelist=qiting-svr1

peer_estimate(){
    source ~/.bashrc
    conda activate peer
    basename=$(basename $1 _log_cpm_for_peer.tsv)
    peer_output_folder="/qitinglab/shenlongxin/metabrain/peer_for_large_cohort"
    Rscript /qitinglab/shenlongxin/metabrain/script/Peer.R $1 \
    45 $peer_output_folder/${basename}_BrainGVEX_peerfactors
}

source ~/.bashrc
conda activate parallel
export -f peer_estimate
parallel --ungroup -j 4 peer_estimate :::: /qitinglab/shenlongxin/metabrain/BrainGVEX/phenotype/tmp/peer_input.txt