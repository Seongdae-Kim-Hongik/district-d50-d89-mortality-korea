#!/usr/bin/env python3
# Part of the public analysis code for deaths from blood and immune disorders (ICD-10 D50-D89) in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
import json, sqlite3, unicodedata
from pathlib import Path
import pandas as pd
import os
ROOT=Path(__file__).resolve().parents[1]
RAW=Path(os.environ['ST_KOSIS_RAW'])
OUT=ROOT/'04_분석/BLDD/gate/E'
OUT.mkdir(parents=True,exist_ok=True)
DB=Path(__import__('os').environ['ST_REF_DATASET'])
con=sqlite3.connect(f'file:{DB}?mode=ro',uri=True)
base=pd.read_sql('select year,key,fbd_region,population from region_year',con)
nfc=lambda s:unicodedata.normalize('NFC',str(s)).strip()
base['key']=base.key.map(nfc);keys=set(base.key)
SIDO={'서울특별시':'서울시','부산광역시':'부산시','대구광역시':'대구시','인천광역시':'인천시','광주광역시':'광주시','대전광역시':'대전시','울산광역시':'울산시','세종특별자치시':'세종시','강원특별자치도':'강원도','전북특별자치도':'전라북도','제주특별자치도':'제주도'}
def key(sido,sg):
 sido=SIDO.get(nfc(sido),nfc(sido));sg=nfc(sg).split('-')[-1]
 if sido=='세종시' or sg=='연기군':return '세종시|세종시'
 if sido=='인천시' and sg=='남구':sg='미추홀구'
 if sido=='경상남도' and sg=='통합창원시':sg='창원시'
 if sg=='군위군':sido='대구시'
 if sido=='충청북도' and sg=='청원군':sg='청주시'
 k=sido+'|'+sg
 if k not in keys and k.endswith('군') and k[:-1]+'시' in keys:k=k[:-1]+'시'
 return k
meta=json.loads((RAW/'DT_1B34E13_meta_ITM.json').read_text())
g={x['ITM_ID']:x for x in meta if x['OBJ_ID']=='B'}
mapcode={c:key(g[c[:2]]['ITM_NM'],x['ITM_NM']) for c,x in g.items() if len(c)==5}
rows=[];checks=[]
for year in range(2011,2026):
 d=json.loads((RAW/f'DT_1B34E13/{year}.json').read_text())
 selected=[x for x in d if x['ITM_ID']=='T1' and x['C3']=='0' and mapcode.get(x['C2']) in keys and x['DT']!='-']
 for x in selected:rows.append(dict(year=year,key=mapcode[x['C2']],source_code=x['C2'],cases=float(x['DT'])))
 nat=float(next(x['DT'] for x in d if x['ITM_ID']=='T1' and x['C3']=='0' and x['C2']=='00'))
 local=sum(float(x['DT']) for x in selected)
 n=json.loads((RAW/f'DT_1B34E01/{year}.json').read_text())
 nat2=float(next(x['DT'] for x in n if x['ITM_ID']=='T1' and x['C2']=='0' and x['C3']=='00'))
 checks.append(dict(year=year,national_E13=nat,national_E01=nat2,selected_sum=local,difference=local-nat,n_keys=len({mapcode[x['C2']] for x in selected})))
check=pd.DataFrame(checks);check.to_csv(OUT/'E_사망전국합대조_BLDD.csv',index=False)
r=pd.DataFrame(rows);r.to_csv(OUT/'E_사망원천지역대조_BLDD.csv',index=False)
print(check.to_string(index=False))
assert (check.national_E13==check.national_E01).all(),'전국 원표 불일치'
assert (check.difference==0).all(),'선택 시군구 합계 불일치: 경계/누락 조사 필요'
assert (check.n_keys==229).all(),'지역키 누락'
assert (r.cases%1==0).all()
print('DEATH_SOURCE_PASS; continuing denominator checks')
BANDS=[f'{lo}-{lo+4}' for lo in range(0,85,5)]+['85+']
FIVE=[f'{lo}-{lo+4}세' for lo in range(0,85,5)]
OLD=['85-89세','90-94세','95-99세','100세 이상']
poprows=[]
for year in range(2011,2025):
 d=pd.read_csv(__import__('os').path.join(__import__('os').environ['ST_FBDZIP'], f'{year}.csv'),encoding='cp949',dtype=str)
 d['행정구역별']=d['행정구역별'].map(nfc);d['연령별']=d['연령별'].map(nfc)
 for sex in ['남자','여자']:d[sex]=pd.to_numeric(d[sex].str.replace(',',''),errors='coerce')
 sido=None
 for _,block in d.groupby((d['행정구역별']!=d['행정구역별'].shift()).cumsum(),sort=False):
  nm=block['행정구역별'].iat[0]
  if nm=='전국':continue
  if nm in SIDO or nm in set(g[x]['ITM_NM'] for x in g if len(x)==2):
   sido=nm
   if SIDO.get(nm,nm)!='세종시':continue
  if sido is None:continue
  k=key(sido,nm)
  if k not in keys:continue
  for sex in ['남자','여자']:
   a=block.drop_duplicates('연령별').set_index('연령별')[sex]
   if pd.isna(a.get('계')):continue
   f=a.reindex(FIVE);o=a.reindex(OLD)
   assert f.notna().all(),(year,k,sex,'missing fine ages')
   assert abs(a['계']-f.sum()-o.fillna(0).sum())<.5,(year,k,sex,'age sum')
   poprows.append(dict(year=year,key=k,sex=sex,**dict(zip(BANDS,list(f)+[o.fillna(0).sum()]))))
meta25=json.loads((RAW/'DT_1B04005N_meta_ITM.json').read_text())
g25={x['ITM_ID']:x for x in meta25 if x['OBJ_ID']=='A'}
d25=json.loads((RAW/'DT_1B04005N/2025.json').read_text())
for code in sorted({x['C1'] for x in d25 if len(x['C1'])==5}):
 k=key(g25[code[:2]]['ITM_NM'],g25[code]['ITM_NM'])
 if k not in keys:continue
 for item,sex in [('T3','남자'),('T4','여자')]:
  vals={int(x['C2']):float(x['DT']) for x in d25 if x['C1']==code and x['ITM_ID']==item and x['DT']!='-'}
  fine=[vals.get(i) for i in range(5,90,5)]
  assert all(v is not None for v in fine),(code,sex,'missing age')
  old=sum(vals.get(i,0) for i in [90,95,100,105])
  assert sum(fine)+old==vals[0],(code,sex,'2025 age sum')
  poprows.append(dict(year=2025,key=k,sex=sex,**dict(zip(BANDS,fine+[old]))))
pop=pd.DataFrame(poprows).groupby(['year','key','sex'],as_index=False)[BANDS].sum()
assert len(pop)==229*15*2,(len(pop),'population missing')
pop['population_sex']=pop[BANDS].sum(axis=1)
checkpop=pop.groupby(['year','key'],as_index=False).population_sex.sum().rename(columns={'population_sex':'population_raw'})
checkpop=checkpop.merge(base,on=['year','key'],validate='one_to_one')
checkpop['difference']=checkpop.population_raw-checkpop.population
checkpop.to_csv(OUT/'E_人口SQLite대조_BLDD.csv',index=False)
pop.to_csv(OUT/'E_성연령인구_BLDD.csv',index=False)
print('population rows',len(pop),'SQLite differences',int((checkpop.difference!=0).sum()))
assert (checkpop.difference==0).all(),'인구 SQLite 차이 검토 필요'
natpop=pop.groupby(['year','sex'])[BANDS].sum()
rate_rows=[];unknown_rows=[]
for year in range(2011,2026):
 d=json.loads((RAW/f'DT_1B34E01/{year}.json').read_text())
 for sexcode,sex in [('1','남자'),('2','여자')]:
  a={x['C3']:float(x['DT']) for x in d if x['ITM_ID']=='T1' and x['C2']==sexcode}
  deaths=[a['03']+a['04']]+[a[f'{lo:02}'] for lo in range(5,85,5)]+[a['85']+a['90']]
  known=sum(deaths);unknown=a['95'];assert known+unknown==a['00']
  unknown_rows.append(dict(year=year,sex=sex,known=known,unknown=unknown,allocation='성·연도 알려진 연령 사망수 비례',factor=a['00']/known))
  for band,count in zip(BANDS,deaths):
   den=natpop.loc[(year,sex),band];assert den>0
   rate_rows.append(dict(year=year,sex=sex,band=band,deaths_known=count,population=den,rate_known=count/den,rate=(count/den)*(a['00']/known)))
rates=pd.DataFrame(rate_rows);rates.to_csv(OUT/'E_전국성연령율_BLDD.csv',index=False)
pd.DataFrame(unknown_rows).to_csv(OUT/'E_연령미상처리_BLDD.csv',index=False)
long=pop.melt(id_vars=['year','key','sex'],value_vars=BANDS,var_name='band',value_name='pop')
z=long.merge(rates,on=['year','sex','band'],validate='many_to_one')
z['E']=z['pop']*z['rate'];z['E_known']=z['pop']*z['rate_known']
e=z.groupby(['year','key'],as_index=False)[['E','E_known']].sum()
case=r.groupby(['year','key'],as_index=False).cases.sum()
result=base.merge(case,on=['year','key'],validate='one_to_one').merge(e,on=['year','key'],validate='one_to_one')
assert len(result)==229*15 and (result.E>0).all()
assert ((result.groupby('year').E.sum()-result.groupby('year').cases.sum()).abs()<1e-8).all()
result['E_std']=result.E;result['offset']=result.population
outpanel=ROOT/'02_패널';outpanel.mkdir(exist_ok=True)
result.to_csv(outpanel/'BLDD_Estd3.csv',index=False)
print('E_BUILD_PASS; N1 covariates, boundary and jump checks pending')
sexchecks=[]
for year in range(2011,2026):
 d=json.loads((RAW/f'DT_1B34E13/{year}.json').read_text())
 lookup={(x['C2'],x['C3']):x['DT'] for x in d if x['ITM_ID']=='T1'}
 for code in {x['C2'] for x in d if x['ITM_ID']=='T1'}:
  vals=[lookup.get((code,s)) for s in ['0','1','2']]
  if all(v=='-' for v in vals):continue
  assert all(v not in ['-',None] for v in vals),(year,code,'partial sex missing')
  vals=list(map(float,vals));sexchecks.append(dict(year=year,source_code=code,total=vals[0],male=vals[1],female=vals[2],difference=vals[0]-vals[1]-vals[2]))
sx=pd.DataFrame(sexchecks);assert (sx.difference==0).all();sx.to_csv(OUT/'E_성별합대조_BLDD.csv',index=False)
ordered=result.sort_values(['key','year']).copy();ordered['prev']=ordered.groupby('key').cases.shift();ordered['next']=ordered.groupby('key').cases.shift(-1)
both=ordered.prev.notna()&ordered.next.notna()
spike=both&(ordered.cases>3*ordered.prev)&(ordered.cases>3*ordered.next)
dip=both&(ordered.prev>3*ordered.cases)&(ordered.next>3*ordered.cases)
jump=ordered.loc[spike|dip,['year','key','cases','prev','next']].copy()
jump['판정']='공식 원표 관측값 유지; 소수 사망 변동 가능, 오류 확정 아님'
jump.to_csv(OUT/'E_사망급변후보_BLDD.csv',index=False)
boundary=pd.read_sql('select year,key,boundary_flag from region_year',con)
boundary=boundary[boundary.boundary_flag.fillna('')!=''];boundary.to_csv(OUT/'E_기준자료경계플래그_BLDD.csv',index=False)
boundary_sensitive={'세종시|세종시','충청남도|공주시','충청북도|청주시','대구시|군위군','경상남도|창원시'}
result['boundary_sensitivity_exclude']=result.key.isin(boundary_sensitive)
result.to_csv(outpanel/'BLDD_Estd3.csv',index=False)
metrics={'cred':{'national_totals_match':True,'population_sqlite_match':True,'sex_sums_match':True,'E_positive':True,'n1_complete':False},'sex_checks':len(sx),'jump_candidates':len(jump),'boundary_flag_rows':len(boundary),'boundary_sensitive_regions':len(boundary_sensitive),'panel_rows':len(result),'year_min':int(result.year.min()),'year_max':int(result.year.max())}
(OUT/'numbers_E_validation_BLDD.json').write_text(json.dumps(metrics,ensure_ascii=False,indent=2))
print('SOURCE_SEX_AND_JUMP_AUDIT_PASS; boundary comparability sensitivity required, N1 not complete')
