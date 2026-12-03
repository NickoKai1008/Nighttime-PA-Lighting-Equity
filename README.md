# Nighttime lighting and gender equity in physical activity

This repository accompanies the study of nighttime physical activity in 25 Asia–Pacific cities. It contains analysis code, public covariate samples, fitted curves and project-level results from the study.

## Recalculate the main curve results

From the repository root, run:

```sh
python analysis/curve_ranges.py
```

This command uses the Python standard library and the supplied study CSVs. It writes three tables to `analysis/output/`.

| Output | Calculation |
| --- | --- |
| `curve_ranges.csv` | Flattening onset, L50 and L90 for women and men, calculated from each fitted nighttime curve in [pooled_curves.csv](Figure_code/Fig3_nonlinear_curve_onset/data/pooled_curves.csv). |
| `paired_onset_ratios.csv` | Women's onset divided by men's within each matched spatial-bootstrap draw, summarised over draws. Across all 25 cities the median is 2.36 (95% interval 1.42–4.37). On residential streets it is 3.79 (1.03–8.48). |
| `combined_land_use_shares.csv` | Combined proportions calculated from the three land-use-specific distributions and their denominators. Below women's onset lie 70.1% of grid-days. Above women's L90 lies 29.5% of the radiance-weighted total. |

## Repository contents

| Part | Files and use |
| --- | --- |
| 1. City context | [City metadata and socioeconomic indicators](data_public/01_city_metadata/). |
| 2. Grid covariates | [Samples of public built-environment covariates](data_public/02_built_environment_200m/). The [Fig. 4a model](Figure_code/Fig4_forestplot_sensitive_plot/README.md#refit-panel-a) has its own complete prepared input tables. |
| 3. Activity–radiance curves | [Model specifications and fitting code](model/README.md), including the shared city-fixed-effect model, and [study curve estimates](Figure_code/Fig3_nonlinear_curve_onset/data/). Fitting the original main curves requires the prepared study grid-day data. |
| 4. Response ranges | [Curve and bootstrap summary code](analysis/curve_ranges.py) for Fig. 3a–d. The paired-draw estimates and land-use totals are supplied with the figure data. |
| 5. Longitudinal comparisons | [Source tables](Figure_code/Fig5_longitudinal_comparison/README.md) for the daylight-fading and public-space renewal analyses. The [Hong Kong calculation](analysis/hong_kong_renewals.py) recomputes the women's and men's night-minus-day contrasts from the 12 projects' daytime and nighttime DIDs. |

## Project comparisons and figure panels

The Hong Kong calculation and the figure scripts use the Python packages listed in [environment.yml](environment/environment.yml). From the repository root:

```sh
conda env create -f environment/environment.yml
conda activate nighttime-pa-lighting-equity
python analysis/hong_kong_renewals.py
python Figure_code/main.py
```

The Hong Kong calculation gives 61.26 additional women's activity records per 200-m cell (95% CI 14.06–108.47) for the night-minus-day contrast, with an empirical P value of 0.006 from 2,000 matched spatial placebo estimates. The four-city slopes, including the women-minus-men difference, are provided in the [Fig. 5g source table](Figure_code/Fig5_longitudinal_comparison/data/g_slopes.csv).

To refit Fig. 4a, run `Rscript --vanilla Figure_code/Fig4_forestplot_sensitive_plot/model/fit.R` from the repository root with [R and mgcv](environment/R_environment_requirements.md) installed. The script uses 2,800,643 nighttime grid-days and checks its 62 coefficient estimates against the panel's source table. For other outputs, see the [figure guide](Figure_code/README.md) and [data availability statement](DATA_AVAILABILITY.md).


## 200-m grid covariates
Please see https://zenodo.org/records/20805360?preview=1&token=eyJhbGciOiJIUzUxMiIsImlhdCI6MTc4MjE3ODAxMywiZXhwIjoxNzk4NzYxNTk5fQ.eyJpZCI6IjhlOTA5MmY0LTIyODktNGExMS1hYjZmLWRiMmM0NDhkNzJjZSIsImRhdGEiOnt9LCJyYW5kb20iOiIzYTA1NzUxZmE1NzY1NDc4YTBiMzRkYzRjNGI0ZGZiOSJ9.nOQqTa9y-i3wfHBEcRII4puZMOA-NYpp0uFFCFwIhGyUOyN6Jn77gn-rX30LEP8ocLGFtpME5qgfQB93DRz3Kg 
