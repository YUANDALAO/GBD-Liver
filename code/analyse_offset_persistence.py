"""Descriptive persistence of within-country etiological offset; no inference from point estimates."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'GBD2023'
d = pd.read_csv(OUT / 'country_trend_sensitivity.csv')
assert not d.duplicated(['country', 'end', 'method']).any()
assert len(d) == 204 * 3 * 3
d['offset'] = (d.viral < 0) & (d.nonviral > 0)
d['full_offset'] = d.offset & (d.total >= 0)
d['offset_excluding_hepatoblastoma'] = (d.viral < 0) & ((d.nonviral-d.hepatoblastoma) > 0)
rows = []
for end, g in d.groupby('end'):
    wide = g.pivot(index='country', columns='method', values='offset')
    common = wide.all(axis=1)
    leaders = g.pivot(index='country', columns='method', values='leader')
    same_leader = leaders.nunique(axis=1).eq(1)
    rows.append(dict(end=int(end), any_method=int(wide.any(axis=1).sum()),
                     all_three_methods=int(common.sum()),
                     same_leader_all_three=int((common & same_leader).sum()),
                     alcohol_all_three=int((common & leaders.eq('alcohol').all(axis=1)).sum()),
                     nash_all_three=int((common & leaders.eq('nash').all(axis=1)).sum())))
pd.DataFrame(rows).to_csv(OUT/'offset_method_agreement.csv', index=False)

changes = pd.read_csv(OUT/'country_changes.csv').query("location_name != 'Global'").copy()
assert not changes.duplicated(['location_name','start_year','end_year']).any()
changes['offset'] = (changes.delta_viral < 0) & (changes.delta_nonviral > 0)
changes['window'] = changes.start_year.astype(str)+'_'+changes.end_year.astype(str)
wide = changes.pivot(index='location_name', columns='window', values='offset')
wide.to_csv(OUT/'offset_window_membership.csv')
base = set(wide.index[wide['2010_2021']])
transitions = []
for window in wide.columns:
    current = set(wide.index[wide[window]])
    transitions.append(dict(window=window,offset_countries=len(current),
                            retained_from_2010_2021=len(base & current),
                            no_longer_offset=len(base-current),new_to_offset=len(current-base)))
pd.DataFrame(transitions).to_csv(OUT/'offset_window_overlap.csv',index=False)
followup = changes[changes.location_name.isin(base)].copy()
followup['state'] = np.select([
    followup.offset & (followup.delta_total < 0),
    followup.offset & (followup.delta_total >= 0),
    (followup.delta_viral < 0) & (followup.delta_nonviral <= 0),
    (followup.delta_viral >= 0) & (followup.delta_nonviral > 0),
], ['partial_offset','full_offset','both_decline_or_nonviral_flat','viral_not_declining_nonviral_rising'],
default='viral_not_declining_nonviral_not_rising')
followup.to_csv(OUT/'earlier_offset_countries_followup.csv',index=False)
followup.groupby(['window','state']).size().rename('countries').reset_index().to_csv(
    OUT/'earlier_offset_followup_counts.csv',index=False)

summary = []
for (start,end), g in changes.groupby(['start_year','end_year']):
    s = g[g.offset].copy()
    # Accounting fraction only: not an intervention effect or a new composite index.
    fraction = s.delta_nonviral / -s.delta_viral
    summary.append(dict(start=int(start),end=int(end),viral_decline=int((g.delta_viral<0).sum()),
        offset=len(s),median_nonviral_increase=float(s.delta_nonviral.median()),
        median_viral_decrease=float((-s.delta_viral).median()),
        median_accounting_fraction=float(fraction.median()),
        fraction_q25=float(fraction.quantile(.25)),fraction_q75=float(fraction.quantile(.75)),
        offset_without_hepatoblastoma=int(((g.delta_viral<0)&((g.delta_nonviral-g.delta_hepatoblastoma)>0)).sum())))
pd.DataFrame(summary).to_csv(OUT/'offset_magnitude_summary.csv',index=False)

# Preserve every country, rather than picking only striking examples.
country = d.copy()
country['accounting_fraction'] = np.where(country.offset, country.nonviral / -country.viral, np.nan)
country.to_csv(OUT/'offset_country_evidence.csv',index=False)
assert len(base)==40
assert all(x['retained_from_2010_2021']+x['no_longer_offset']==40 for x in transitions)
assert np.allclose(d.total,d.viral+d.nonviral,atol=1e-9)
print(json.dumps({'method_agreement':rows,'window_overlap':transitions,'magnitudes':summary},indent=2))
