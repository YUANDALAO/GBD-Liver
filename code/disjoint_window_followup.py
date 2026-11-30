"""Exploratory, nonoverlapping calendar-window follow-up; same GBD release, not external validation."""
from pathlib import Path
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parent
p=pd.read_csv(root/'GBD2023/asmr_panel.csv').query("location_name != 'Global'")
cols=['viral','nonviral','total','alcohol','nash','hbv','hcv','other','hepatoblastoma']
def delta(a,b):
    x=p[p.year==a].set_index('location_name')[cols]
    y=p[p.year==b].set_index('location_name')[cols]
    assert len(x)==len(y)==204
    z=y-x
    assert np.allclose(z.total,z.viral+z.nonviral,atol=1e-9)
    z['state']=np.select([
        (z.viral<0)&(z.nonviral>0)&(z.total<0),
        (z.viral<0)&(z.nonviral>0)&(z.total>=0),
        (z.viral<0)&(z.nonviral<=0),
        (z.viral>=0)&(z.nonviral>0)],
        ['partial_offset','full_offset','viral_down_nonviral_not_up','viral_not_down_nonviral_up'],
        default='viral_not_down_nonviral_not_up')
    return z
a=delta(2010,2019)
b=delta(2020,2023)
z=a.add_prefix('early_').join(b.add_prefix('late_'))
z['early_offset']=z.early_state.isin(['partial_offset','full_offset'])
z.to_csv(root/'GBD2023/disjoint_window_country_followup.csv')
tab=pd.crosstab(z.early_state,z.late_state)
tab.to_csv(root/'GBD2023/disjoint_window_transitions.csv')
summary=z.groupby(['early_offset','late_state']).size().rename('countries').reset_index()
summary.to_csv(root/'GBD2023/disjoint_window_summary.csv',index=False)
assert tab.to_numpy().sum()==204
print(summary.to_string(index=False))
print('Among early offset, strictly both increasing:',int(((z.late_viral>0)&(z.late_nonviral>0)&z.early_offset).sum()))
print('Early offset n:',int(z.early_offset.sum()))
