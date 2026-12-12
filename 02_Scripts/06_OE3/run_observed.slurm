#!/bin/bash
#SBATCH --job-name=oex4d_oe2vc
#SBATCH --partition=cpu,A4000,AI,L40
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --array=1-4
#SBATCH --output=/home/jgarces/SubMarineX/06_Logs/%x_%A_t%a.out
#SBATCH --error=/home/jgarces/SubMarineX/06_Logs/%x_%A_t%a.err

# SubMarineX - OE2: vertical class (surface / mixed / subsurface) of the events of each level.
# QOS: max 4 jobs per user, so 4 tasks; task k processes levels k, k+4, k+8, ... Levels already done are skipped.
source ~/miniforge3/bin/activate
conda activate oceanex4d
cd ~/SubMarineX
mapfile -t TAGS < <(ls 05_Results/03_Detection/MHW | grep -E '^z[0-9]+_' | sort)
echo "Task $SLURM_ARRAY_TASK_ID | ${#TAGS[@]} levels | node $(hostname) | partition $SLURM_JOB_PARTITION | start $(date)"
for ((i = SLURM_ARRAY_TASK_ID - 1; i < ${#TAGS[@]}; i += 4)); do
  TAG=${TAGS[$i]}
  if [[ -f 05_Results/06_OE3/01_Observed/oe2_vc_${TAG}.nc ]]; then echo "$TAG: ya existe"; continue; fi
  python -u 02_Scripts/06_OE3/01_vertical_class.py --level "$TAG" --root ~/SubMarineX || echo "$TAG: ERROR"
done
echo "End $(date)"
