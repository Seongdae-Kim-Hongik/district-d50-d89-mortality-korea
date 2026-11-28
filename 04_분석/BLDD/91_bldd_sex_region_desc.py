#!/usr/bin/env python3
# Part of the public analysis code for deaths from blood and immune disorders (ICD-10 D50-D89) in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
import os, json, pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); G = os.path.join(H, "gate", "E")
S = pd.read_csv(os.path.join(G, "E_성별합대조_BLDD.csv")); M = pd.read_csv(os.path.join(G, "E_사망원천지역대조_BLDD.csv"))
S = S.merge(M[["year", "source_code", "key"]], on=["year", "source_code"], how="inner", validate="many_to_one")
S = S[S.year <= 2024].groupby(["year", "key"], as_index=False)[["male", "female"]].sum()
pop = pd.read_csv(os.path.join(G, "E_성연령인구_BLDD.csv")); R = pd.read_csv(os.path.join(G, "E_전국성연령율_BLDD.csv"))
bands = [c for c in pop.columns if c not in ("year", "key", "sex", "population_sex")]
L = pop.melt(id_vars=["year", "key", "sex"], value_vars=bands, var_name="band", value_name="pop").merge(R[["year", "sex", "band", "rate"]], on=["year", "sex", "band"], validate="many_to_one")
L["E"] = L["pop"] * L.rate; E = L[L.year <= 2024].groupby(["year", "key", "sex"], as_index=False).E.sum().pivot_table(index=["year", "key"], columns="sex", values="E").reset_index()
E = E.rename(columns={"남자": "E_male", "여자": "E_female"}); D = S.merge(E, on=["year", "key"], validate="one_to_one")
sido = D.key.str.split("|").str[0]
D["region"] = sido.map(lambda s: "south-east" if s in ("부산시", "울산시", "경상남도") else ("capital" if s in ("서울시", "인천시", "경기도") else "other"))
out = {}
D2 = D[sido == "부산시"].assign(region="busan")
for rg, d in list(D.groupby("region")) + [("busan", D2)]:
    out[rg] = dict(male_obs=float(d.male.sum()), male_exp=float(d.E_male.sum()), male_OE=float(d.male.sum() / d.E_male.sum()),
                   female_obs=float(d.female.sum()), female_exp=float(d.E_female.sum()), female_OE=float(d.female.sum() / d.E_female.sum()))
tot = dict(male=float(D.male.sum()), female=float(D.female.sum()), male_E=float(D.E_male.sum()), female_E=float(D.E_female.sum()))
json.dump(dict(note="post hoc descriptive, not modelled", regions=out, totals=tot), open(os.path.join(H, "results_v2", "S91_sex_region_OE.json"), "w"), indent=1, ensure_ascii=False)
print(json.dumps(out, indent=1)); print(tot)
