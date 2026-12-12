#!/bin/bash
# SubMarineX - Validation steps 5-7: metrics, regional summary and figure data (Fig02_Validation, validation app).
# Run from the repository root after steps 1-4:  bash 02_Scripts/02_Validation/run_05_07_summaries.sh
M=05_Results/02_Validation/02_Matchups
O=05_Results/02_Validation/03_Metrics
mkdir -p "$O"
python 02_Scripts/02_Validation/05_validation_summary.py  --matchups "$M" --out "$O"
python 02_Scripts/02_Validation/06_validation_regions.py  --matchups "$M/matchups_ArgoCTD_1993-2022.csv.gz" --out "$O"
python 02_Scripts/02_Validation/07_validation_by_region.py --matchups "$M/matchups_ArgoCTD_1993-2022.csv.gz" --out "$O"
