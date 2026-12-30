#!/bin/bash -l
#SBATCH --job-name=gpu_test
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:10:00
#SBATCH --output=logs/%x-%j.out

module load Miniforge3
conda activate $BIGWORK/envs/scfm-base

nvidia-smi
python -c "import torch; x = torch.ones(3, device='cuda'); print(torch.cuda.get_device_name(0), x.sum().item())"
