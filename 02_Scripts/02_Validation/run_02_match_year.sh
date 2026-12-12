#!/bin/bash
# SubMarineX - Validation step 2: match the CORA profiles of one year with GLORYS12 thetao (36 levels).
# Run from the repository root:  bash 02_Scripts/02_Validation/run_02_match_year.sh 1993   (years already done are skipped)
Y=${1:?Give the year}
IN=05_Results/02_Validation/01_Profiles
OUT=05_Results/02_Validation/02_Matchups
mkdir -p "$OUT"
if [ -f "$OUT/matchups_${Y}.csv.gz" ]; then echo "$Y already done"; exit 0; fi
python 02_Scripts/02_Validation/02_match_cora_glorys.py --profiles "$IN/cora_profiles_${Y}_domain.csv.gz" \
  --glorys-dir 03_Data/01_Thetao --year "$Y" --out "$OUT" \
  > "$OUT/log_match_${Y}.txt" 2>&1 && echo "$Y done" || echo "$Y ERROR (see $OUT/log_match_${Y}.txt)"
