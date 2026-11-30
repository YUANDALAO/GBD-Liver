"""Exploratory descriptive checks, added 2026-11-13; no inferential claims."""
from pathlib import Path
import pandas as pd
import numpy as np
import json

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'GBD2023'
p = pd.read_csv(OUT/'asmr_panel.csv').query("location_name != 'Global'")
t = pd.read_csv(OUT/'country_trend_sensitivity.csv')
causes = ['hbv','hcv','alcohol','nash','other','hepatoblastoma']
summaries, details = [], []
for start,end in [(2010,2023),(2010,2021),(2010,2019),(2020,2023)]:
    a = p[p.year==start].set_index('location_name')
    b = p[p.year==end].set_index('location_name')
    d = b[causes+['viral','nonviral','total']] - a[causes+['viral','nonviral','total']]
    assert len(d)==204 and not d.isna().any().any()
    assert np.allclose(d[causes].sum(axis=1), d.total, atol=1e-10)
    d['start'],d['end'] = start,end
    # Separate net nonviral increase from individual increases hidden within that net.
    d['nonviral_gross_increase'] = d[['alcohol','nash','other','hepatoblastoma']].clip(lower=0).sum(axis=1)
    d['nonviral_gross_decrease'] = -d[['alcohol','nash','other','hepatoblastoma']].clip(upper=0).sum(axis=1)
    assert np.allclose(d.nonviral, d.nonviral_gross_increase-d.nonviral_gross_decrease)
    d['offset'] = (d.viral<0)&(d.nonviral>0)
    d['total_decline'] = d.total<0
    for eps in [0,.01,.025,.05,.10]:
        totaldown = d.total < -eps
        # Both directions must clear the same exploratory numerical margin.
        hidden = totaldown & (d.nonviral>eps)
        alcohol_hidden = totaldown & (d.alcohol>eps)
        nash_hidden = totaldown & (d.nash>eps)
        summaries.append(dict(start=start,end=end,threshold=eps,total_decline=int(totaldown.sum()),
            total_decline_nonviral_rise=int(hidden.sum()),
            total_decline_alcohol_rise=int(alcohol_hidden.sum()),
            total_decline_nash_rise=int(nash_hidden.sum()),
            total_decline_any_nonviral_category_rise=int((totaldown & (d[['alcohol','nash','other','hepatoblastoma']].max(axis=1)>eps)).sum()),
            offset=int(((d.viral < -eps)&(d.nonviral>eps)).sum())))
    details.append(d.reset_index())
pd.DataFrame(summaries).to_csv(OUT/'hidden_increases_summary.csv',index=False)
pd.concat(details).to_csv(OUT/'hidden_increases_country.csv',index=False)

# All possible intervals at least five years long, not a sample of independent replicates.
windows=[]
for start in range(2010,2019):
    for end in range(start+5,2024):
        a=p[p.year==start].set_index('location_name')
        b=p[p.year==end].set_index('location_name')
        dv=b.viral-a.viral; dn=b.nonviral-a.nonviral
        windows.append(pd.DataFrame({'country':dv.index,'start':start,'end':end,
           'viral':dv.values,'nonviral':dn.values,'total':(dv+dn).values,
           'offset':((dv<0)&(dn>0)).values}))
w=pd.concat(windows,ignore_index=True)
w.to_csv(OUT/'all_windows_country.csv',index=False)
w.groupby(['start','end']).agg(offset=('offset','sum')).reset_index().to_csv(OUT/'all_windows_summary.csv',index=False)
stability=w.groupby('country').agg(intervals=('offset','size'),offset_intervals=('offset','sum'))
stability['descriptive_interval_fraction']=stability.offset_intervals/stability.intervals
# Fractions summarize this chosen grid; they are not probabilities or confidence levels.
full=t[(t.end==2023)&(t.method=='endpoint')].set_index('country')
for eps,label in [(0,'zero'),(.05,'005')]:
    q=t[t.end==2023].copy()
    q['offset']=(q.viral < -eps)&(q.nonviral>eps)
    counts=q.groupby('country').offset.sum()
    stability[f'methods_offset_{label}']=counts
stability=stability.join(full[['viral','nonviral','total','leader']])
stability.to_csv(OUT/'full_period_stability.csv')
stable=stability[(stability.methods_offset_zero==3)]
result={'full_period_all_three_methods':len(stable),
        'full_period_all_three_methods_005':int((stability.methods_offset_005==3).sum()),
        'interval_count_per_country':int(stability.intervals.iloc[0]),
        'zero_threshold_summaries':[x for x in summaries if x['threshold']==0],
        'stable_countries':stable.index.tolist(),
        'boundary':'Exploratory point estimates; overlapping intervals are not independent and interval fractions are not probabilities.'}
(OUT/'strengthening_summary.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result,indent=2))
