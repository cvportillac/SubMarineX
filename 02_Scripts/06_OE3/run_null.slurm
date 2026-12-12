#!/bin/bash
#SBATCH --job-name=oex4d_null25
#SBATCH --partition=cpu,A4000,AI,L40,RTXPRO
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=20:00:00
#SBATCH --array=1-4
#SBATCH --output=/home/jgarces/SubMarineX/06_Logs/%x_%A_t%a.out
#SBATCH --error=/home/jgarces/SubMarineX/06_Logs/%x_%A_t%a.err

# SubMarineX - OE3 null model of the vertical coherence (event coincidence analysis with time-shift surrogates).
# Surface event series shifted circularly by K = 3..27 whole years (25 surrogates; 36 levels each).
# Shifts < 3 years (and > 27, i.e. < 3 years the other way round) are excluded so that multi-year ENSO
# persistence does not leak into the null. Already computed shifts (3, 7, 11, 17) are skipped file by file.
# Only 4 array tasks (QOS: max 4 submitted jobs per account); each task loops over every 4th shift:
#   task 1: 3 7 11 15 19 23 27 | task 2: 4 8 12 16 20 24 | task 3: 5 9 13 17 21 25 | task 4: 6 10 14 18 22 26
source ~/miniforge3/bin/activate
conda activate oceanex4d
cd ~/SubMarineX
echo "Task $SLURM_ARRAY_TASK_ID | node $(hostname) | start $(date)"
for K in $(seq $((SLURM_ARRAY_TASK_ID + 2)) 4 27); do
echo "== shift $K y  $(date)"
for TAG in $(ls 05_Results/03_Detection/MHW | grep -E '^z[0-9]+_' | sort); do
  F=05_Results/06_OE3/02_Null/shift$(printf %02d $K)/oe2_vc_${TAG}.nc
  [[ -f $F ]] && continue
  python -u 02_Scripts/06_OE3/01_vertical_class.py --level "$TAG" --shift "$K" --root ~/SubMarineX | grep -E "MHW|MCS|ERROR" || echo "$TAG: ERROR"
done
done
echo "End $(date)"
