from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent / 'GBD2023'
panel = pd.read_csv(root/'asmr_panel.csv').query("location_name != 'Global'")
causes = ['alcohol', 'nash', 'hepatoblastoma', 'other']
cols = causes + ['total', 'viral', 'nonviral']
countries = []
summary = []
for end in [2019, 2021, 2023]:
    for country, group in panel.query('year <= @end').groupby('location_name'):
        g = group.sort_values('year').set_index('year')[cols]
        assert list(g.index) == list(range(2010,end+1))
        x = g.index.to_numpy()-g.index.to_numpy().mean()
        slope = g.mul(x,axis=0).sum()/sum(x*x)
        for method, change, base in [
            ('endpoint', g.iloc[-1]-g.iloc[0], g.iloc[0]),
            ('three_year_mean', g.tail(3).mean()-g.head(3).mean(), g.head(3).mean()),
            ('annual_OLS', slope*(end-2010), g.iloc[0])]:
            # For annual fits, scale the fitted absolute change by the observed baseline.
            assert abs(change.total-change.viral-change.nonviral)<1e-8
            assert min(base.alcohol,base.nash)>0
            rank=change[causes].sort_values(ascending=False)
            countries.append(dict(country=country,end=end,method=method,**change.to_dict(),
                baseline_alcohol=base.alcohol,baseline_nash=base.nash,leader=rank.index[0],
                lead_margin=rank.iloc[0]-rank.iloc[1],
                relative_gap_pp=100*(change.nash/base.nash-change.alcohol/base.alcohol),
                absolute_gap=change.alcohol-change.nash))
detail=pd.DataFrame(countries)
for (end,method), d in detail.groupby(['end','method']):
    for eps in [0,0.01,0.025,0.05,0.10]:
        v=d[d.viral < -eps]
        s=v[v.nonviral > eps]
        for margin in sorted({0,eps}):
            keep=s[s.lead_margin>margin]
            # Require both types to increase for literal "grew faster" comparisons.
            pair=s[(s.nash>0)&(s.alcohol>0)&(s.relative_gap_pp>0)&(s.absolute_gap.abs()>margin)]
            summary.append(dict(end=end,method=method,change_cutoff=eps,rank_margin=margin,
                viral_down=len(v),offset=len(s),net_rise=(s.total>eps).sum(),
                net_fall=(s.total < -eps).sum(),near_flat=(s.total.abs()<=eps).sum(),
                clear_leaders=len(keep),alcohol_first=(keep.leader=='alcohol').sum(),
                nash_first=(keep.leader=='nash').sum(),both_grow_nash_faster=len(pair),
                alcohol_larger=(pair.absolute_gap>0).sum(),
                nash_relative_lead_all=(s.relative_gap_pp>0).sum(),
                reversal_all=((s.relative_gap_pp>0)&(s.absolute_gap>margin)).sum()))
out=pd.DataFrame(summary)
out.to_csv(root/'boundary_sensitivity.csv',index=False)
detail.to_csv(root/'country_trend_sensitivity.csv',index=False)
print(out.query('end==2021 and rank_margin==change_cutoff').to_string(index=False))
print(out.query('end==2023 and rank_margin==change_cutoff and change_cutoff in [0,0.05]').to_string(index=False))
