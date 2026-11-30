"""Process GBD mortality exports and calculate signed changes in age-standardised mortality.

Usage: python analyse_etiology.py --release 2023 --input file.zip --out GBD2023
No uncertainty intervals for contrasts are fabricated from marginal bounds.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd

CAUSES = {
    'Liver cancer': 'total',
    'Liver cancer due to hepatitis B': 'hbv',
    'Liver cancer due to hepatitis C': 'hcv',
    'Liver cancer due to alcohol use': 'alcohol',
    'Liver cancer due to NASH': 'nash',
    'Hepatoblastoma': 'hepatoblastoma',
    'Liver cancer due to other causes': 'other',
}
CHILDREN = ['hbv', 'hcv', 'alcohol', 'nash', 'hepatoblastoma', 'other']
NONVIRAL = ['alcohol', 'nash', 'hepatoblastoma', 'other']


def load(paths):
    frames, manifest = [], []
    for path in paths:
        raw = path.read_bytes()
        manifest.append({'file': path.name, 'bytes': len(raw),
                         'sha256': hashlib.sha256(raw).hexdigest()})
        if path.suffix.lower() == '.zip':
            with zipfile.ZipFile(io.BytesIO(raw)) as z:
                if z.testzip() is not None:
                    raise ValueError('ZIP CRC failed: ' + str(path))
                for name in z.namelist():
                    if name.lower().endswith('.csv'):
                        frames.append(pd.read_csv(io.BytesIO(z.read(name))))
        else:
            frames.append(pd.read_csv(io.BytesIO(raw)))
    if not frames:
        raise ValueError('No CSV data found')
    return pd.concat(frames, ignore_index=True), manifest


def analyse(df, release, manifest, out):
    required = ['measure_name','metric_name','age_name','sex_name','cause_name',
                'location_id','location_name','year','val','lower','upper']
    if not set(required).issubset(df):
        raise ValueError('Missing official columns: ' + str(set(required)-set(df)))
    for col, allowed in [('measure_name', {'Deaths'}), ('metric_name', {'Rate'}),
                         ('age_name', {'Age-standardized'}),
                         ('sex_name', {'Both','Both sexes'})]:
        if not set(df[col]).issubset(allowed):
            raise ValueError('Unexpected selection: ' + col + ': ' + str(set(df[col])))
    if set(df.cause_name) != set(CAUSES):
        raise ValueError('Unexpected/incomplete official cause names: ' + str(set(df.cause_name)))
    if df[required].isna().any().any():
        raise ValueError('Missing data in required fields')
    if not np.isfinite(df[['val','lower','upper']].to_numpy()).all():
        raise ValueError('Nonfinite estimates')
    if not ((df.lower <= df.val) & (df.val <= df.upper) & (df.lower >= 0)).all():
        raise ValueError('Invalid marginal uncertainty bounds')
    df = df.copy()
    df['cause'] = df.cause_name.map(CAUSES)
    keys = ['location_id','year','cause']
    if df.duplicated(keys).any():
        raise ValueError('Duplicate location-year-cause records; do not silently pool exports')
    nloc, nyear = df.location_id.nunique(), df.year.nunique()
    if len(df) != nloc * nyear * len(CAUSES):
        raise ValueError('Incomplete location-year-cause grid')
    wide = df.pivot(index=['location_id','location_name','year'], columns='cause', values='val')
    wide['sum_children'] = wide[CHILDREN].sum(axis=1)
    wide['additivity_error'] = wide.total - wide.sum_children
    wide['viral'] = wide.hbv + wide.hcv
    wide['nonviral'] = wide[NONVIRAL].sum(axis=1)
    # Tolerance only guards machine rounding, not substantive sensitivity.
    if not np.allclose(wide.total, wide.sum_children, rtol=1e-5, atol=1e-8):
        raise ValueError('Parent-child additivity failed; investigate definitions before analysis')
    wide = wide.reset_index()
    years = set(df.year)
    windows = [(2010,2021),(2010,2019),(2019,2023),(2010,2023),
               (2015,2021),(2015,2023),(1990,2021),(2000,2021)]
    results = []
    for start, end in windows:
        if not {start,end}.issubset(years):
            continue
        a = wide[wide.year == start].set_index(['location_id','location_name'])
        b = wide[wide.year == end].set_index(['location_id','location_name'])
        d = b[CHILDREN+['total','viral','nonviral']] - a[CHILDREN+['total','viral','nonviral']]
        d = d.add_prefix('delta_')
        d['start_year'], d['end_year'], d['release'] = start, end, release
        d['viral_start'] = a.viral
        d['viral_end'] = b.viral
        d['total_start'], d['total_end'] = a.total, b.total
        d['nonviral_gross_increase'] = d[['delta_'+c for c in NONVIRAL]].clip(lower=0).sum(axis=1)
        d['nonviral_gross_decrease'] = -d[['delta_'+c for c in NONVIRAL]].clip(upper=0).sum(axis=1)
        d['nash_share_of_nonviral_gross_increase'] = (
            d.delta_nash.clip(lower=0) / d.nonviral_gross_increase.replace(0,np.nan))
        d['pattern'] = np.select([
            (d.delta_viral < -1e-8) & (d.delta_nonviral <= 1e-8),
            (d.delta_viral < -1e-8) & (d.delta_nonviral > 1e-8) & (d.delta_total < -1e-8),
            (d.delta_viral < -1e-8) & (d.delta_nonviral > 1e-8) & (d.delta_total >= -1e-8),
            (d.delta_viral >= -1e-8) & (d.delta_nonviral > 1e-8),
        ], ['viral_decline_without_nonviral_net_increase','partial_offset',
            'full_offset_or_overrun','viral_not_declining_nonviral_increasing'],
            default='other_pattern')
        # Absolute-rate changes remain primary; no unstable offset ratio is used.
        results.append(d.reset_index())
    if not results:
        raise ValueError('No prespecified endpoint window available')
    out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out/'official_raw.csv', index=False)
    wide.to_csv(out/'asmr_panel.csv', index=False)
    res = pd.concat(results, ignore_index=True)
    res.to_csv(out/'country_changes.csv', index=False)
    country = res[res.location_name != 'Global']
    country.groupby(['start_year','end_year','pattern']).size().rename('countries').reset_index().to_csv(out/'pattern_counts.csv', index=False)
    res[res.location_name == 'Global'].to_csv(out/'global_changes.csv', index=False)
    mapping = df[['cause_id','cause_name']].drop_duplicates() if 'cause_id' in df else df[['cause_name']].drop_duplicates()
    mapping.to_csv(out/'official_cause_mapping.csv', index=False)
    audit = {'release':release,'rows':len(df),'locations_including_global':nloc,
             'countries_excluding_global':df.loc[df.location_name!='Global','location_id'].nunique(),
             'years': sorted(int(y) for y in years),'causes':7,
             'max_parent_child_abs_error':float(wide.additivity_error.abs().max()),
             'input_files':manifest,'contrast_uncertainty':'Not estimated: no joint draws supplied',
             'classification':'Point-estimate descriptive accounting; not causal or biological mechanism'}
    (out/'audit.json').write_text(json.dumps(audit, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(audit, ensure_ascii=False))
    print(country.groupby(['start_year','end_year','pattern']).size().to_string())


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--release', type=int, choices=[2021,2023], required=True)
    ap.add_argument('--input', type=Path, nargs='+', required=True)
    ap.add_argument('--out', type=Path, required=True)
    args = ap.parse_args()
    frame, sources = load(args.input)
    analyse(frame, args.release, sources, args.out)
