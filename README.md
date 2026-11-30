# Liver cancer mortality

Analysis and figure code for *Nonviral offsets to declines in viral liver cancer mortality, 2010–2023 (GBD 2023)*.

- [Results and figure legends](docs/results.md)
- [Supplementary Tables S2–S6](docs/results.md#supplementary-tables)
- [Analysis and figure scripts](code/)

The figures and tables use the same numbering as the manuscript and Supplementary Information. Table S1 is shown in the results report. The downloadable supplementary tables contain study estimates, model statistics and sample counts. The IHME export and the historical input panels are obtained separately.

## Figure and table index

| Manuscript item | Scripts in `code/` |
| --- | --- |
| Figure 1 | `figure_historical_mortality.R` |
| Figures 2–3 and Table S1 | `figure_geography_and_covariates.R`, `integration/refit_mortality_associations.R` |
| Figure 4 | `analyse_etiology.py`, `analyse_offset_patterns.py`, `figure_cause_contributions.R` |
| Figure 5 and Figure S1 | `analyse_offset_persistence.py`, `disjoint_window_followup.py`, `figure_annual_trajectories.R`, `figure_annual_summary.R` |
| Figure 6, Figure S3 and Table S2 | `integration/recompute_disease_associations.py`, `figure_disease_associations.R`, `figure_complete_diseases.R` |
| Figure 7 | `projection/scenario_2050.R` |
| Figure S2 | `boundary_sensitivity.py`, `compare_country_rankings.py`, `figure_country_stability.R` |
| Figures S4–S8 and Tables S3–S4 | `integration/analyse_context_endpoints.py`, `figure_context_domains.R` |
| Figure S9 | `figure_context_geography.R` |
| Figure S10 and Tables S5–S6 | `integration/analyse_context_regions.py`, `figure_context_regions.R` |

## Run the analyses

Run the commands from `code/`. Python requires NumPy, pandas, SciPy and statsmodels. R requires fixest, ggplot2, patchwork, scales, svglite, ragg, sf, rnaturalearth and rnaturalearthdata.

Get the GBD 2023 input from the [IHME GBD Results Tool](https://vizhub.healthdata.org/gbd-results/) with GBD 2023, Deaths, Rate, Both sexes, Age-standardized, All Population, 2010–2023, and the Global and national estimates for the 204 locations. Select liver cancer and its six categories due to hepatitis B, hepatitis C, alcohol use, NASH, other causes and hepatoblastoma. The manuscript records request identifier `20b2bd0c1566ad0e1bf2f1a696352629`. Save the matching export as `GBD2023/official_raw.csv` or pass the downloaded ZIP to `--input`.

```sh
python analyse_etiology.py --release 2023 --input GBD2023/official_raw.csv --out GBD2023
python boundary_sensitivity.py
python analyse_offset_persistence.py
python analyse_offset_patterns.py
python disjoint_window_followup.py
python compare_country_rankings.py
Rscript projection/scenario_2050.R GBD2023/asmr_panel.csv outputs/projection
```

The historical workflow takes the country panels described in the Supplementary Information. Its starting point is the extracted study archive, and the scripts cover analysis from those inputs onward. Place the following files in `GBD2021/`.

| File | Input structure |
| --- | --- |
| `liver_mortality_1990_2021.csv` | Country, region and year keys with mortality columns including `Death`, `MaleDeath`, `FemaleDeath` and age-specific `Death_*` values in the stored units described in the SI |
| `mortality_association_panel.csv` | Country and year keys, age-standardised mortality and the contextual predictors used in the fixed-effects models |
| `disease_mortality_panel.csv` | `region`, `country`, `disease`, `year`, `death_rate` |
| `disease_dictionary.csv` | `key`, `label` |
| `context_endpoints_all_domains.csv` | `region`, `country`, `domain`, `predictor`, `year`, `value` |

```sh
Rscript integration/refit_mortality_associations.R
python integration/recompute_disease_associations.py
Rscript integration/verify_disease_correlations.R
python integration/analyse_context_endpoints.py
python integration/analyse_context_regions.py
python integration/verify_context_regions.py
Rscript run_figures.R
```

The results report is available as Markdown and HTML. Open `docs/index.html` locally, or use `docs/` as the GitHub Pages publishing folder to serve it online. Rebuild the HTML from the repository root with `python docs/render_report.py` after installing the Python Markdown package.

Source: Institute for Health Metrics and Evaluation. Used with permission. All rights reserved.
