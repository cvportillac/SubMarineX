#!/bin/bash
#SBATCH --job-name=oex4d_en4
#SBATCH --partition=cpu,A4000,AI,L40,RTXPRO
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=/home/jgarces/SubMarineX/06_Logs/%x_%j.out
#SBATCH --error=/home/jgarces/SubMarineX/06_Logs/%x_%j.err
# SubMarineX - OE2: GLORYS12 vs EN4.2.2 zone-mean temperature trend profiles (0-1062 m) -> 05_OE2/02_en4_check.py
source ~/miniforge3/bin/activate
conda activate oceanex4d
cd ~/SubMarineX
echo "Job $SLURM_JOB_ID | node $(hostname) | start $(date)"
python -u 02_Scripts/05_OE2/02_en4_check.py --root ~/SubMarineX
echo "End $(date)"
