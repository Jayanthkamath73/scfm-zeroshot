#!/bin/bash -l
#SBATCH --job-name=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out

module load Miniforge3
conda activate $BIGWORK/envs/scfm-base

cd ~/scfm-zeroshot
python $1
