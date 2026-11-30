"""Independent scipy/statsmodels check of every reported regional coefficient and HC3 variance."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
import statsmodels.api as sm
root=Path(__file__).resolve().parents[1]
out=root/'GBD2021'
p=pd.read_csv(out/'context_endpoints_all_domains.csv')
l=pd.read_csv(out/'liver_mortality_1990_2021.csv')
y=l[l.country!='Global'].pivot(index='country',columns='year',values='Death')*100000
r=pd.read_csv(out/'context_regional_associations.csv')
checked=0;variance_checked=0;max_r=max_v=0.
for (domain,key),g in p.groupby(['domain','predictor']):
    w=g.pivot(index='country',columns='year',values='value')
    reg=g[['country','region']].drop_duplicates().set_index('country').region
    for contrast in ['level_2021','change_2010_2021']:
        a=w[2021] if contrast=='level_2021' else w[2021]-w[2010]
        b=y[2021] if contrast=='level_2021' else y[2021]-y[2010]
        z=pd.concat([a.rename('x'),b.rename('y'),reg],axis=1).replace([np.inf,-np.inf],np.nan).dropna()
        for row in r[(r.domain==domain)&(r.predictor==key)&(r.contrast==contrast)&(r.status=='estimated')].itertuples():
            s=z[z.region==row.region]
            assert len(s)==row.countries
            expected=spearmanr(s.x,s.y).statistic
            assert abs(expected-row.rho)<1e-12
            max_r=max(max_r,abs(expected-row.rho));checked+=1
            if row.variance_status=='estimated':
                ranks=s[['x','y']].rank();ranks=(ranks-ranks.mean())/ranks.std(ddof=0)
                fit=sm.OLS(ranks.y,sm.add_constant(ranks.x)).fit(cov_type='HC3')
                v=fit.cov_params().loc['x','x']
                assert np.isclose(v,row.hc3_variance,rtol=1e-9,atol=1e-12)
                max_v=max(max_v,abs(v-row.hc3_variance));variance_checked+=1
print(dict(coefficients_verified=checked,variances_verified=variance_checked,max_rho_difference=max_r,max_variance_difference=max_v))
