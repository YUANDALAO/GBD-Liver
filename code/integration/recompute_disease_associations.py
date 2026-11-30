"""Cross-country burden and change associations; no country-year pseudoreplication."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

root=Path(__file__).resolve().parents[1]
out=root/'GBD2021'
p=pd.read_csv(out/'disease_mortality_panel.csv')
definitions=pd.read_csv(out/'disease_dictionary.csv')
labels=dict(zip(definitions.iloc[:,0],definitions.iloc[:,1]))
overlap={'HBV','HCV','NAFLD'}
excluded={'LiverCancer':'index outcome','Neoplasms':'parent cancer aggregate','TotalCancers':'parent cancer aggregate',
'NeonatalDisorders':'infant-only definition','NeonatalInfections':'infant-only definition','PTBirth':'infant-only definition','SIDS':'infant-only definition','BPH':'male-only definition',
'ProstateCancer':'sex-specific disease','TesticularCancer':'sex-specific disease','CervicalCancer':'sex-specific disease','OvarianCancer':'sex-specific disease','UterineCancer':'sex-specific disease','UterineFibroids':'sex-specific disease','EctopicPregnancy':'sex-specific disease','PMS':'sex-specific disease','MaleInfertility':'sex-specific disease','FemaleInfertility':'sex-specific disease'}
wide={y:p[p.year==y].pivot(index='country',columns='disease',values='death_rate') for y in [2010,2021]}
change=wide[2021]-wide[2010]
tables={'burden_2021':wide[2021],'change_2010_2021':change}
rows=[]
for contrast,t in tables.items():
    for disease in sorted(t.columns):
        status=excluded.get(disease,'')
        pair=t[['LiverCancer',disease]].dropna() if disease!='LiverCancer' else pd.DataFrame()
        if not status and len(pair)<150:status='fewer than 150 complete countries'
        if not status and (pair.nunique()<2).any():status='constant variable'
        rho=float(spearmanr(pair.iloc[:,0],pair.iloc[:,1]).statistic) if not status else np.nan
        rows.append({'contrast':contrast,'disease':disease,'source_name':labels.get(disease,disease),'countries':len(pair),'rho':rho,'status':status or 'estimated','total_related_burden':disease in overlap})
result=pd.DataFrame(rows)
result.to_csv(out/'disease_associations_complete.csv',index=False)
core=['CLD','AlcoholUseDisorder','T2DM','CKD','IHD','Stroke']
historical_liver=pd.read_csv(out/'liver_mortality_1990_2021.csv')
historical_liver=historical_liver[historical_liver.country!='Global']
outcomes=[c for c in historical_liver.columns if c=='Death' or c in ['MaleDeath','FemaleDeath'] or c.startswith('Death_')]
li={y:historical_liver[historical_liver.year==y].set_index('country')[outcomes]*100000 for y in [2010,2021]}
ld=li[2021]-li[2010]
age_rows=[]
for disease in core:
    for outcome in outcomes:
        pair=pd.concat([ld[outcome].rename('liver'),change[disease].rename('other')],axis=1).dropna()
        valid=len(pair)>=150 and (pair.nunique()>=2).all()
        age_rows.append({'disease':disease,'outcome':outcome,'countries':len(pair),'rho':float(spearmanr(pair.liver,pair.other).statistic) if valid else np.nan})
pd.DataFrame(age_rows).to_csv(out/'disease_liver_age_change_associations.csv',index=False)
network=['LiverCancer']+core
edges=[]
for i,a in enumerate(network):
    for b in network[i+1:]:
        pair=change[[a,b]].dropna()
        valid=len(pair)>=150 and (pair.nunique()>=2).all()
        edges.append({'source':a,'target':b,'countries':len(pair),'rho':float(spearmanr(pair[a],pair[b]).statistic) if valid else np.nan})
pd.DataFrame(edges).to_csv(out/'disease_change_network_edges.csv',index=False)
for name,t in tables.items():t.to_csv(out/f'disease_{name}_source.csv')
summary={k:{'estimated':int(((result.contrast==k)&(result.status=='estimated')).sum())} for k in tables}
(out/'disease_associations_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
print(json.dumps(summary))
print(result[result.disease.isin(['HBV','HCV','CLD','NAFLD','Diabetes','T2DM','CKD','IHD','Stroke','AlcoholUseDisorder'])].to_string(index=False))
