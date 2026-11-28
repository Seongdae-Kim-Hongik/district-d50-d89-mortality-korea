#!/usr/bin/env python3
# Part of the public analysis code for deaths from blood and immune disorders (ICD-10 D50-D89) in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
import os, json, shutil
import pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); os.chdir(H)
B = ["세종시세종시", "충청남도공주시", "충청북도청주시", "대구시군위군", "경상남도창원시"]
P = pd.read_csv("panel_BLDD_v2.csv"); assert set(B) <= set(P.fbd_region)
P.loc[P.fbd_region.isin(B), "cases"] = float("nan"); P.to_csv("panel_BLDD_v2bx.csv", index=False)
for f in ["config_BLDD_{}.json", "panel_INFO_BLDD_{}.json", "panel_META_BLDD_{}.csv"]: shutil.copy(f.format("v2"), f.format("v2bx"))
c = json.load(open("config_BLDD_v2bx.json")); c["sens_note"] = "design variant: outcomes of five boundary-change districts set to missing"; json.dump(c, open("config_BLDD_v2bx.json", "w"), ensure_ascii=False, indent=1)
print("cells set to missing:", int(P.cases.isna().sum()))
