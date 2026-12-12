#!/bin/bash
# SubMarineX - Validation step 1: extract the CORA profiles of one year inside the study domain.
# Run from the repository root:  bash 02_Scripts/02_Validation/run_01_extract_year.sh 1993   (years already done are skipped)
Y=${1:?Give the year}
OUT=05_Results/02_Validation/01_Profiles
mkdir -p "$OUT"
if [ -f "$OUT/cora_profiles_${Y}_domain.csv.gz" ]; then echo "$Y already done"; exit 0; fi
python 02_Scripts/02_Validation/01_extract_cora_profiles.py --cora-dir 03_Data/02_InSitu_CORA --year "$Y" --out "$OUT" \
  > "$OUT/log_extract_${Y}.txt" 2>&1 && echo "$Y done" || echo "$Y ERROR (see $OUT/log_extract_${Y}.txt)"
