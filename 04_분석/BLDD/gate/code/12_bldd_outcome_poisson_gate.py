#!/usr/bin/env python3
# Part of the public analysis code for deaths from blood and immune disorders (ICD-10 D50-D89) in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
import os, pandas as pd, numpy as np
from scipy.stats import poisson
B = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.dirname(os.path.dirname(os.path.dirname(B)))
E = pd.read_csv(os.path.join(ROOT, "02_패널", "BLDD_Estd3v.csv")); E = E[E.year <= 2024].sort_values(["fbd_region", "year"])
g = E.groupby("fbd_region")
E["nb"] = g.cases.transform(lambda s: (s.shift(1) + s.shift(-1)) / 2); E["nbE"] = g.E_std.transform(lambda s: (s.shift(1) + s.shift(-1)) / 2)
lam = (E.nb * E.E_std / E.nbE).clip(lower=0.5); E["p_up"] = poisson.sf(E.cases - 1, lam)
cell = E[E.nb.notna() & (E.p_up < 1e-4) & (E.cases >= 3 * E.nb.clip(lower=1))]
E["pre3"] = g.cases.transform(lambda s: s.rolling(3).mean()); E["post3"] = g.cases.transform(lambda s: s[::-1].rolling(3).mean()[::-1].shift(-1))
step = E[(E.pre3 >= 2) & ((E.post3 >= 3 * E.pre3) | (E.post3 <= E.pre3 / 3))]
cell[["fbd_region", "year", "cases", "nb", "E_std", "p_up"]].to_csv(os.path.join(B, "tables", "G02b_outcome_poisson_flags.csv"), index=False, encoding="utf-8-sig")
step[["fbd_region", "year", "pre3", "post3"]].to_csv(os.path.join(B, "tables", "G02c_outcome_steps.csv"), index=False, encoding="utf-8-sig")
print("포아송 이상 칸", len(cell), "계단", len(step)); print(cell.to_string()); print(step.to_string())
