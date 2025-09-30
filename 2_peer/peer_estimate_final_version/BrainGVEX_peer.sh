#!/bin/sh
#SBATCH -J peer_BrainGVEX
#SBATCH -N 1
#SBATCH -n 4
#SBATCH --cpus-per-task=2
#SBATCH -p qitinglab
#SBATCH -e peer_BrainGVEX.error
#SBATCH -o peer_BrainGVEX.out 
#SBATCH -A qitinglab-grp
#SBATCH --mem=60G
#SBATCH --nodelist=qiting-svr1


peer(){
source ~/.bashrc
conda activate peer
Rscript /qitinglab/shenlongxin/metabrain/script/peer_estimate/BrainGVEX_peer.R $1
}

source ~/.bashrc
conda activate parallel
export -f peer
parallel --ungroup --jobs 4 peer ::: Augment_GX_bed_updatename.csv Gencode_GX_bed_updatename.csv Augment_TX_bed_updatename.csv Gencode_TX_bed_updatename.csv