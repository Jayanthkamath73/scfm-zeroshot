#!/bin/bash -l
#SBATCH --job-name=gpu
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=4G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x-%j.out

module load Miniforge3
conda activate $BIGWORK/envs/${2:-scfm-base}

cd ~/scfm-zeroshot
python $1
