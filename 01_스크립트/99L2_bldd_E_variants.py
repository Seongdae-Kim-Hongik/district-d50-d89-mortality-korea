#!/usr/bin/env python3
# Part of the public analysis code for deaths from blood and immune disorders (ICD-10 D50-D89) in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
import os, pandas as pd, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SK = os.path.dirname(HERE); G = os.path.join(SK, "04_분석", "BLDD", "gate", "E")
E = pd.read_csv(os.path.join(SK, "02_패널", "BLDD_Estd3.csv"))
pop = pd.read_csv(os.path.join(G, "E_성연령인구_BLDD.csv")); R = pd.read_csv(os.path.join(G, "E_전국성연령율_BLDD.csv"))
bands = [c for c in pop.columns if c not in ("year", "key", "sex", "population_sex")]
L = pop.melt(id_vars=["year", "key", "sex"], value_vars=bands, var_name="band", value_name="pop")
Ra = R.assign(d=R.rate * R.population).groupby(["year", "band"], as_index=False)[["d", "population"]].sum(); Ra["rate_age"] = Ra.d / Ra.population
La = L.groupby(["year", "key", "band"], as_index=False)["pop"].sum().merge(Ra[["year", "band", "rate_age"]], on=["year", "band"], validate="many_to_one")
La["E_age"] = La["pop"] * La.rate_age; Ea = La.groupby(["year", "key"], as_index=False).E_age.sum()
E = E.merge(Ea, on=["year", "key"], validate="one_to_one")
cr = E.groupby("year").apply(lambda d: d.cases.sum() / d.population.sum()).rename("cr").reset_index(); E = E.merge(cr, on="year"); E["E_crude"] = E.population * E.cr
for c in ["E_age", "E_crude"]:
    s = E.groupby("year")[c].transform("sum"); t = E.groupby("year").cases.transform("sum"); E[c] = E[c] * t / s
for c in ["E_std", "E_age", "E_crude", "E_known"]:
    assert (E[c] > 0).all(), c
chk = E.groupby("year")[["cases", "E_std", "E_age", "E_crude"]].sum(); assert (chk.sub(chk.cases, axis=0).abs() < 1e-6).drop(columns="cases").all().all(), chk
E.drop(columns="cr").to_csv(os.path.join(SK, "02_패널", "BLDD_Estd3v.csv"), index=False, encoding="utf-8-sig")
print(chk.head(3)); print("상관 E_std~E_age", round(np.corrcoef(E.E_std, E.E_age)[0, 1], 4), "E_std~E_crude", round(np.corrcoef(E.E_std, E.E_crude)[0, 1], 4))
