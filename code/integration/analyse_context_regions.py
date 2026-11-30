"""Regional ecological rank associations; no selection by coefficient or P value."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata, chi2

root=Path(__file__).resolve().parents[1]
out=root/'GBD2021'
p=pd.read_csv(out/'context_endpoints_all_domains.csv')
l=pd.read_csv(out/'liver_mortality_1990_2021.csv')
l=l[l.country!='Global'].copy()
l['ASMR']=l.Death*100000
y=l.pivot(index='country',columns='year',values='ASMR')
regions=p[['country','region']].drop_duplicates().set_index('country').region
assert regions.index.is_unique
rows=[];tests=[]
for (domain,key),g in p.groupby(['domain','predictor']):
    w=g.pivot(index='country',columns='year',values='value')
    raw=w.to_numpy()
    scale=np.nanmax(np.abs(raw)) if np.isfinite(raw).any() else 0
    tol=max(1e-12,scale*1e-10)
    for contrast,a,b in [('level_2021',w[2021],y[2021]),('change_2010_2021',w[2021]-w[2010],y[2021]-y[2010])]:
        z=pd.concat([a.rename('x'),b.rename('y'),regions],axis=1).replace([np.inf,-np.inf],np.nan)
        usable=[]
        for region in sorted(regions.unique()):
            s=z[z.region==region].dropna()
            n=len(s); status='estimated';rho=var=np.nan;variance_status='coefficient not estimated'
            if n<8: status='fewer than eight complete countries'
            elif np.ptp(s.x)<=tol or np.ptp(s.y)<=1e-12: status='insufficient variation'
            else:
                # Standardized within-region average ranks; slope equals Spearman rho.
                x=rankdata(s.x);v=rankdata(s.y)
                x=(x-x.mean())/x.std(ddof=0);v=(v-v.mean())/v.std(ddof=0)
                X=np.column_stack([np.ones(n),x]);inv=np.linalg.inv(X.T@X)
                beta=inv@X.T@v;res=v-X@beta
                h=np.sum((X@inv)*X,axis=1)
                rho=float(beta[1])
                variance_status='unit leverage; HC3 undefined'
                if np.all(1-h>1e-10):
                    cov=inv@(X.T@(((res/(1-h))**2)[:,None]*X))@inv
                    var=float(cov[1,1])
                    variance_status='estimated' if var>1e-14 else 'zero residual variance'
                if np.isfinite(var) and var>1e-14:
                    usable.append((rho,var,n))
            rows.append((domain,key,contrast,region,n,rho,var,status,variance_status))
        k=len(usable);N=sum(q[2] for q in usable)
        Q=P=np.nan;status='insufficient regional coverage'
        if k>=3 and N>=50:
            est=np.array([q[0] for q in usable]);vari=np.array([q[1] for q in usable])
            weights=1/vari;mean=np.sum(weights*est)/sum(weights)
            Q=float(np.sum(weights*(est-mean)**2));P=float(chi2.sf(Q,k-1));status='estimated'
        tests.append((domain,key,contrast,k,N,Q,k-1 if k else 0,P,status))
r=pd.DataFrame(rows,columns=['domain','predictor','contrast','region','countries','rho','hc3_variance','status','variance_status'])
t=pd.DataFrame(tests,columns=['domain','predictor','contrast','regions','countries','wald_chi2','df','p','status'])
ix=t.index[t.status=='estimated'];pv=t.loc[ix,'p'].to_numpy();order=np.argsort(pv)
adj=np.minimum.accumulate((pv[order]*len(pv)/np.arange(1,len(pv)+1))[::-1])[::-1]
t['q']=np.nan;t.loc[ix[order],'q']=np.minimum(adj,1)
r.to_csv(out/'context_regional_associations.csv',index=False)
t.to_csv(out/'context_regional_heterogeneity.csv',index=False)
print('Regional rows',len(r),'estimated',sum(r.status=='estimated'))
print(t.groupby(['domain','contrast','status']).size().to_string())
print('Tests',len(ix),'BH q < 0.05',sum(t.q<.05))
