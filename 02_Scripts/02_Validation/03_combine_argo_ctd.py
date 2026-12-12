#!/usr/bin/env python3
"""
SubMarineX - Validation step 3: combine the yearly CORA-GLORYS12 matchups into one file with Argo and CTD only.

Only Argo floats (PR_PF) and CTD casts (PR_CT_CTD) are kept for the whole validation; XBT/MBT, hydrocasts and
marine mammals are left out so that every metric and figure uses the same, homogeneous set of instruments.

Input   05_Results/02_Validation/02_Matchups/matchups_<year>.csv.gz        (02_match_cora_glorys.py)
Output  05_Results/02_Validation/02_Matchups/matchups_ArgoCTD_1993-2022.csv.gz
Run     python 02_Scripts/02_Validation/03_combine_argo_ctd.py            (from the repository root)
"""
import glob, os
import pandas as pd

D = "05_Results/02_Validation/02_Matchups"
files = sorted(f for f in glob.glob(os.path.join(D, "matchups_[0-9][0-9][0-9][0-9].csv.gz")))
assert files, f"No yearly matchups in {D}"
mu = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
mu = mu[mu["category"].isin(["PR_PF", "PR_CT_CTD"])]
out = os.path.join(D, "matchups_ArgoCTD_1993-2022.csv.gz")
mu.to_csv(out, index=False)
print(f"{len(files)} yearly files -> {out}")
print(mu.groupby("category").agg(pairs=("obs", "size"), profiles=("profile_id", "nunique")))
