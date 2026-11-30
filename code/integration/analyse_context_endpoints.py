"""Descriptive correlations across countries, retaining coverage and exclusions."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
root=Path(__file__).resolve().parents[1]
out=root/'GBD2021'
p=pd.read_csv(out/'context_endpoints_all_domains.csv')
l=pd.read_csv(out/'liver_mortality_1990_2021.csv')
l=l[l.country!='Global'];l['ASMR']=l.Death*100000
rows=[]
for (domain,predictor),g in p.groupby(['domain','predictor']):
    w=g.pivot(index='country',columns='year',values='value')
    y=l.pivot(index='country',columns='year',values='ASMR')
    for contrast,a,b in [('level_2021',w[2021],y[2021]),('change_2010_2021',w[2021]-w[2010],y[2021]-y[2010])]:
        z=pd.concat([a.rename('x'),b.rename('y')],axis=1).replace([np.inf,-np.inf],np.nan).dropna()
        raw_scale=np.nanmax(np.abs(w.to_numpy())) if np.isfinite(w.to_numpy()).any() else 0
        tol=max(1e-12,raw_scale*1e-10)
        varied=len(z)>0 and np.ptp(z.x)>tol and np.ptp(z.y)>1e-12
        status='estimated' if len(z)>=50 and varied else 'insufficient coverage or variation'
        rho=float(spearmanr(z.x,z.y).statistic) if status=='estimated' else np.nan
        rows.append((domain,predictor,contrast,len(z),rho,status))
result=pd.DataFrame(rows,columns=['domain','predictor','contrast','countries','rho','status'])
result.to_csv(out/'context_endpoint_associations.csv',index=False)
print(result.groupby(['domain','contrast','status']).size().to_string())
