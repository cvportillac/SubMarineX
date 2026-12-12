#!/bin/bash
#SBATCH --job-name=oex4d_det
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=3-00:00:00
#SBATCH --output=/home/jgarces/SubMarineX/06_Logs/%x_%j.out
#SBATCH --error=/home/jgarces/SubMarineX/06_Logs/%x_%j.err

# SubMarineX - Objective 1: MHW + MCS detection and QC over a group of GLORYS levels.
# The QOS allows at most 4 jobs per user (running + pending), so instead of an
# array the 35 remaining levels (2-36) are split into 4 interleaved groups:
#   sbatch --job-name=oex4d_det_g0 run_detect_levels.slurm 0   -> levels 2, 6, 10, ..., 34
#   sbatch --job-name=oex4d_det_g1 run_detect_levels.slurm 1   -> levels 3, 7, 11, ..., 35
#   sbatch --job-name=oex4d_det_g2 run_detect_levels.slurm 2   -> levels 4, 8, 12, ..., 36
#   sbatch --job-name=oex4d_det_g3 run_detect_levels.slurm 3   -> levels 5, 9, 13, ..., 33
# Levels already finished (events file of MCS present) are skipped, so a group can be relaunched safely.
G=${1:?Give the group number 0-3}
source ~/miniforge3/bin/activate
conda activate oceanex4d
ROOT=~/SubMarineX
echo "Group $G | node $(hostname) | CPUs $SLURM_CPUS_PER_TASK | start $(date)"

for L in $(seq $((2 + G)) 4 36); do
  LEV=$(printf "z%02d" "$L")
  FILE=$(ls $ROOT/03_Data/01_Thetao/thetao_GLORYS12_P1D_PacCol_${LEV}_*m_1993-2022.nc)
  TAG=$(basename "$FILE" | sed -E 's/.*_(z[0-9]+_[0-9.]+m)_.*/\1/')
  if [ -f "$ROOT/05_Results/03_Detection/MCS/$TAG/mcs_${TAG}_events.nc" ]; then
    echo "== $TAG already done, skipping"; continue
  fi
  echo "== $TAG start $(date)"
  python -u $ROOT/02_Scripts/03_Detection/01_detect_level.py \
    --file "$FILE" --kind both \
    --out $ROOT/05_Results/03_Detection \
    --threads "$SLURM_CPUS_PER_TASK"
  python -u $ROOT/02_Scripts/03_Detection/02_qc_level.py \
    --level "$TAG" \
    --events-root $ROOT/05_Results/03_Detection \
    --out $ROOT/05_Results/03_Detection/00_QC
  echo "== $TAG end $(date)"
done
echo "Group $G finished $(date)"
