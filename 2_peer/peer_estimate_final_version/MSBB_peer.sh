#!/bin/sh
#SBATCH -J peer_MSBB
#SBATCH -N 1
#SBATCH -n 16
#SBATCH --cpus-per-task=2
#SBATCH -p qitinglab
#SBATCH -e peer_MSBB.error
#SBATCH -o peer_MSBB.out 
#SBATCH -A qitinglab-grp
#SBATCH --mem=160G
#SBATCH --nodelist=qiting-svr2


peer(){
source ~/.bashrc
conda activate peer
Rscript /qitinglab/shenlongxin/metabrain/script/peer_estimate/MSBB_peer.R $1 $2
}

source ~/.bashrc
conda activate parallel
export -f peer
parallel --ungroup --jobs 16 peer ::: Augment_GX_bed_updatename.csv Gencode_GX_bed_updatename.csv Augment_TX_bed_updatename.csv Gencode_TX_bed_updatename.csv ::: BM10 BM22 BM36 BM44