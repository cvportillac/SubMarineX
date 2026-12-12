#!/bin/bash
#SBATCH --job-name=oex4d_clim
#SBATCH --partition=cpu,A4000
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/home/jgarces/SubMarineX/06_Logs/%x_%j.out
#SBATCH --error=/home/jgarces/SubMarineX/06_Logs/%x_%j.err

# SubMarineX - Validation step 3: add the heatwave3 GLORYS12 daily climatology to the Argo/CTD matchups
source ~/miniforge3/bin/activate
conda activate oceanex4d
cd ~/SubMarineX
echo "Job $SLURM_JOB_ID | node $(hostname) | partition $SLURM_JOB_PARTITION | start $(date)"
python -u 02_Scripts/02_Validation/04_add_glorys_clim.py \
  --matchups 05_Results/02_Validation/02_Matchups/matchups_ArgoCTD_1993-2022.csv.gz \
  --clim-dir 05_Results/03_Detection/MHW \
  --out      05_Results/02_Validation/02_Matchups/matchups_ArgoCTD_1993-2022_clim.csv.gz
echo "End $(date)"
