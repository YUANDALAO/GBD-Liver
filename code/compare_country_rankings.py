from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent/'GBD2023'
d=pd.read_csv(root/'country_trend_sensitivity.csv')
rows=[]
for (end,method), g in d.groupby(['end','method']):
    offset=(g.viral<0)&(g.nonviral>0)
    for scope, sel in [('all_countries',g),('offset_countries',g[offset])]:
        pair=sel[(sel.alcohol>0)&(sel.nash>0)]
        for margin in [0,0.01,0.025,0.05,0.1]:
            rev=pair[(pair.relative_gap_pp>0)&(pair.absolute_gap>margin)]
            rows.append(dict(end=end,method=method,scope=scope,margin=margin,
                eligible_countries=len(sel),both_increasing=len(pair),
                nash_faster=(pair.relative_gap_pp>0).sum(),
                reversed_ranking=len(rev),
                countries=' | '.join(sorted(rev.country))))
pd.DataFrame(rows).to_csv(root/'ranking_margin_separate.csv',index=False)
print(pd.DataFrame(rows).query("end==2021 and method=='endpoint'").to_string(index=False))
s=d[(d.end==2021)&(d.method=='endpoint')]
rev=s[(s.viral<0)&(s.nonviral>0)&(s.alcohol>0)&(s.nash>0)&(s.relative_gap_pp>0)&(s.absolute_gap>0)]
print(rev[['country','baseline_alcohol','baseline_nash','alcohol','nash','absolute_gap']].sort_values('absolute_gap',ascending=False).round(4).to_string(index=False))
