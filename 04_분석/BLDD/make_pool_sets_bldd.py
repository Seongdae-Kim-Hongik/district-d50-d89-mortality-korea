#!/usr/bin/env python3
# Part of the public analysis code for deaths from blood and immune disorders (ICD-10 D50-D89) in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
import os, json, hashlib, copy
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); PAN = os.path.join(ROOT, "02_패널")
POOL = "EXT_canonical_pool_BLDD.csv"
P = pd.read_csv(os.path.join(PAN, POOL), encoding="utf-8-sig"); assert len(P) == 229 * 14 and P.notna().all().all()
FORCED = ["urban_population_share", "physicians_per_1000", "sex_ratio", "fiscal_independence", "pop80_share"]
NEG = ["hit_and_run_rate", "traffic_culture_index", "fires_per_10000"]
HYP1 = ["walking_rate", "moderate_pa_rate", "public_sport_fac_per100k", "village_sport_fac_per100k", "obesity_rate", "smoking_rate", "high_risk_drinking", "basic_livelihood_rate", "screening_uptake"]
HYP2 = ["anaemia_suspected_share", "basic_livelihood_rate", "medical_aid1_per100k", "tertiary_educated_share", "living_alone_elderly", "im_specialists_per100k", "ltc_hospitals_per100k_65", "ill_defined_death_share"]
SENS = ["beds_per_1000", "general_hosp_per100k", "screening_uptake"]
X = lambda L: ["ext__" + v for v in L]; XK = lambda v: "ext__" + v
EXP1 = {"walking_rate": "- (걷기 실천율: 신체활동 → 만성 염증·노쇠 감소 → 빈혈·면역 질환 사망 감소; 체육 경로 주 가설)",
        "moderate_pa_rate": "- (중강도 신체활동: 면역 기능·근감소 예방; 체육 경로 주 가설)",
        "public_sport_fac_per100k": "- (공공체육시설: 신체활동 기회 구조; 체육 경로 주 가설)",
        "village_sport_fac_per100k": "- (마을체육시설, 정정판; 체육 경로 주 가설)",
        "obesity_rate": "± (비만: 만성 염증 + / 영양 결핍 빈혈 −, 결과 전 양측)", "smoking_rate": "+ (흡연: 골수·면역 손상)", "high_risk_drinking": "+ (고위험음주: 영양 결핍 빈혈·골수 억제)",
        "basic_livelihood_rate": "+ (박탈: 영양 결핍·의료 접근 장벽)", "screening_uptake": "- (검진 수검: 빈혈 조기 발견)"}
EXP2 = {"anaemia_suspected_share": "+ (검진 빈혈 의심 비율: 지역 빈혈 부담 → 혈액 질환 사망)",
        "basic_livelihood_rate": "+ (기초생활 수급률: 영양 결핍·접근 장벽)", "medical_aid1_per100k": "+ (의료급여 1종: 중증 빈곤·장애 집단)",
        "tertiary_educated_share": "- (고등교육: 건강 문해·조기 진단)", "living_alone_elderly": "+ (독거노인: 영양·돌봄 공백)",
        "im_specialists_per100k": "± (내과 전문의: 진단·치료 접근 − / 진단 사인 기록 + , 결과 전 양측)",
        "ltc_hospitals_per100k_65": "+ (요양병원: 사망 장소·사인 기재 관행)",
        "ill_defined_death_share": "- (불명확 사인 비율: 사인 미상 처리가 많으면 특정 사인 D50–D89 기록 감소)"}
SETS1 = {"S1_narrative_full": X(HYP1), "S2_core": X(["walking_rate", "public_sport_fac_per100k", "obesity_rate", "basic_livelihood_rate", "screening_uptake"]),
         "S3_physical_activity": X(["walking_rate", "moderate_pa_rate", "public_sport_fac_per100k", "village_sport_fac_per100k"]),
         "S4_lifestyle_risk": X(["obesity_rate", "smoking_rate", "high_risk_drinking"]), "S5_deprivation_care": X(["basic_livelihood_rate", "screening_uptake"]),
         "S6_risk_deprivation": X(["obesity_rate", "smoking_rate", "high_risk_drinking", "basic_livelihood_rate", "screening_uptake"])}
SETS2 = {"S1_narrative_full": X(HYP2), "S2_core": X(["anaemia_suspected_share", "basic_livelihood_rate", "im_specialists_per100k", "ill_defined_death_share"]),
         "S3_anaemia_burden": X(["anaemia_suspected_share"]), "S4_deprivation": X(["basic_livelihood_rate", "medical_aid1_per100k", "tertiary_educated_share", "living_alone_elderly"]),
         "S5_care_certification": X(["im_specialists_per100k", "ltc_hospitals_per100k_65", "ill_defined_death_share"]),
         "S6_burden_deprivation": X(["anaemia_suspected_share", "basic_livelihood_rate", "medical_aid1_per100k", "tertiary_educated_share"])}
pov = [{"year": 2023, "fbd_region": "경상남도창원시", "population": 1009038, "source": "KOSIS DT_1YL20651E 2023 통합창원시 계(교정 인구 ~/sk_popfix)"}]
LAB = "sex-and-age-standardised expected deaths, 2 sexes x 18 five-year age bands (national deaths from diseases of the blood and blood-forming organs and certain disorders involving the immune mechanism, ICD-10 D50-D89, by sex and age, KOSIS DT_1B34E01, same year; district resident population by sex and age), annual expected = observed totals, 2011-2024"
WIN = {"W1_2011-15": [2011, 2015], "W2_2016-19": [2016, 2019], "W3_2020-24": [2020, 2024]}
def make(path):
    hyp, sets, exp = (HYP1, SETS1, EXP1) if path == "v1" else (HYP2, SETS2, EXP2)
    sens = [v for v in SENS + (HYP2 if path == "v1" else HYP1) if v not in hyp and v not in FORCED]
    sens = list(dict.fromkeys(sens))
    allv = ["bldd_cases", "bldd_pop"] + FORCED + NEG + list(dict.fromkeys(HYP1 + HYP2 + SENS))
    return {"tag": "BLDD", "outcome_column": "ext__bldd_cases",
     "outcome_label_en": "Deaths from diseases of the blood and blood-forming organs and certain disorders involving the immune mechanism (ICD-10 D50-D89), by district of residence (Statistics Korea cause-of-death statistics, KOSIS DT_1B34E13, annual)",
     "disease_en": "Deaths from blood and immune disorders (ICD-10 D50-D89)", "disease_ko": "혈액·조혈기관·면역 질환 사망(D50–D89)",
     "pathway": ("체육 경로 std3 v1(비감염 결과): 체육 4지표 + 생활습관 위험 + 박탈·검진" if path == "v1" else "사인 역학 v2: 빈혈 부담·박탈·사인 기재(진단·요양병원·불명확 사인)") ,
     "selection_basis": "데스크 리젝 재투고(34 §1): N0 건너뜀, 종속변수 정의만 36 자료지도·종속변수 장부 213행",
     "offset": "ext__bldd_pop", "exclude_years": [], "forced": X(FORCED), "negative_controls": X(NEG),
     "offset_E_column": "E_std", "offset_E_file": "BLDD_Estd3v.csv", "offset_E_label": LAB,
     "graph": "593-edge contact graph, ST_GRAPH=04_분석/BLDD/graph_593.graph", "population_override": pov, "sensitivity_only_extra": X(sens),
     "version": f"std3 {path} ({'physical-activity pathway' if path == 'v1' else 'cause-of-death epidemiology pathway'}), deaths from blood and immune disorders, 2011-2024",
     "fixed_on": "2026-11-28 (공변량 모형 적합 전 고정; 열람한 것 = E 빌더 검증·풀 기술통계뿐, 계수 미열람)",
     "sets": sets, "transform": {XK(v): "none" for v in FORCED + NEG + list(dict.fromkeys(HYP1 + HYP2 + SENS))},
     "expected_direction": {XK(k): v for k, v in exp.items()},
     "evidence": {XK(k): "근거 문헌은 정독 단계에서 확정(적합 전에는 방향과 기전만 고정)" for k in hyp},
     "rules": {"likelihood": "forced-only 모형 WAIC 낮은 쪽(Poisson/NB)", "set_choice": "WAIC 최소, 4 이내면 변수 적은 세트", "credible": "95% CrI 1 제외", "vif_drop": 10, "vif_action": "drop", "multiverse_specs": (200 if path == "v1" else 127),
               "main_model_note": "주모형 = S1_narrative_full(가설 + 강제통제 5). 세트를 다시 바꾸지 않음.", "main_set": "S1_narrative_full",
               "years": [2011, 2024], "windows": WIN, "covid_post_from": 2020, "windows_note": "시리즈 표준 3창(결과 전 고정)."},
     "note": "BLDD = 거주지 기준 D50–D89 사망(KOSIS 사인 50항목 중 혈액·면역). 원표 '-' = 0(전국 합 E13·E01·지역 합 일치로 확인). 연간 572–912건, 칸 중앙값 2.",
     "extra_columns": {"ext__" + v: [POOL, v] for v in allv}}
VERS = {"std3": None, "s577": ("민감도: 그래프만 queen 577", {}), "s2": ("민감도: 80세 이상 비율 강제통제 없음", {"forced": X(FORCED[:4])}),
        "sc": ("민감도: 조(粗) E", {"offset_E_column": "E_crude", "offset_E_label": "crude E (population x national annual crude rate)"}),
        "s8": ("민감도: 연령만 표준화 E(남녀 합 18구간)", {"offset_E_column": "E_age", "offset_E_label": "age-only standardised E"}),
        "known": ("민감도: 연령 미상 사망 미배분 E", {"offset_E_column": "E_known", "offset_E_label": "sex-and-age standardised E without allocation of deaths of unknown age"}),
        "x2021": ("민감도: 2020–2021 제외(코로나19 시기)", {"exclude_years": [2020, 2021]}),
        "medaid": ("민감도: 의료급여 1종 강제 추가(박탈 지표와 같은 집단 구성 통제)", {"forced": X(FORCED + ["medical_aid1_per100k"])})}
H = []
for path in ["v2"]:
    for ver, spec in VERS.items():
        j = make(path)
        if spec:
            j["sens_note"] = spec[0]; j.update(copy.deepcopy(spec[1]))
            if "forced" in spec[1]:
                j["sensitivity_only_extra"] = [v for v in j["sensitivity_only_extra"] if v not in j["forced"]]
                for s in j["sets"]: j["sets"][s] = [v for v in j["sets"][s] if v not in j["forced"]]
        name = ver if path == "v1" else "v2" + ("" if ver == "std3" else ver)
        fp = os.path.join(HERE, f"sets_BLDD_{name}.json"); json.dump(j, open(fp, "w"), ensure_ascii=False, indent=1)
        H.append(f"sets_BLDD_{name}.json sha256={hashlib.sha256(open(fp, 'rb').read()).hexdigest()}")
rows = []
for path, hyp, exp in [("v2", HYP2, EXP2)]:
    rows += [dict(path=path, variable=XK(v), role="hypothesis", expected_direction=exp[v]) for v in hyp]
rows += [dict(path="both", variable=XK(v), role="forced_control", expected_direction="통제") for v in FORCED] + [dict(path="both", variable=XK(v), role="negative_control", expected_direction="0") for v in NEG]
hp = os.path.join(HERE, "hypothesis_table_BLDD.csv"); pd.DataFrame(rows).to_csv(hp, index=False, encoding="utf-8-sig")
H.append("hypothesis_table_BLDD.csv sha256=" + hashlib.sha256(open(hp, "rb").read()).hexdigest())
open(os.path.join(HERE, "sets_BLDD_hash_before_fit.txt"), "w").write("# sets_BLDD json and hypothesis table SHA-256, before fitting\n" + "\n".join(H) + "\n")
print("\n".join(H))
