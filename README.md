# Nighttime lighting and gender equity in physical activity

This repository accompanies the study of nighttime physical activity in 25 Asia–Pacific cities. It contains analysis code, public covariate samples, fitted curves and main results from the study.

## Recalculate the main curve results

Download the repository and unzip it. With Python installed, the curve example runs immediately using the standard library on a desktop CPU. From the repository root, run

```sh
python analysis/curve_ranges.py
```

The example runs in under a second on our test desktop and writes three tables to `analysis/output/`.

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

The Hong Kong calculation and the figure scripts use the packages in [environment.yml](environment/environment.yml). Allow a few minutes to create the Conda environment, depending on download speed. From the repository root, run

```sh
conda env create -f environment/environment.yml
conda activate nighttime-pa-lighting-equity
python analysis/hong_kong_renewals.py
python Figure_code/main.py
```

The Hong Kong calculation gives 61.26 additional women's activity records per 200-m cell (95% CI 14.06–108.47) for the night-minus-day contrast, with an empirical P value of 0.006 from 2,000 matched spatial placebo estimates. The four-city slopes, including the women-minus-men difference, are provided in the [Fig. 5g source table](Figure_code/Fig5_longitudinal_comparison/data/g_slopes.csv).

To refit Fig. 4a, run `Rscript --vanilla Figure_code/Fig4_forestplot_sensitive_plot/model/fit.R` from the repository root with [R and mgcv](environment/R_environment_requirements.md) installed. The script uses 2,800,643 nighttime grid-days and checks its 62 coefficient estimates against the panel's source table. For other outputs, see the [figure guide](Figure_code/README.md) and [data availability statement](DATA_AVAILABILITY.md).

## Tested software and other data

We tested the Python examples on Windows 10 Pro (22H2) with Python 3.8.5, NumPy 1.23.1, pandas 2.0.3, SciPy 1.9.1, Matplotlib 3.7.5 and Pillow 10.4.0. The supplied Conda file specifies Python 3.11 for a new installation. The Hong Kong calculation took about two seconds on a desktop CPU. Drawing the available panels takes a few minutes. The Fig. 4a refit uses R and mgcv, with versions and setup in the [R requirements](environment/R_environment_requirements.md).

To analyse other fitted curves, use the columns and radiance units in the [Fig. 3 tables](Figure_code/Fig3_nonlinear_curve_onset/README.md). The functions `curve_range` and `paired_ratios` in `analysis/curve_ranges.py` calculate curve summaries and paired contrasts separately. The full script checks its outputs against the published tables. For the Hong Kong calculation, supply the same columns as `d_project_changes.csv` and `ef_spatial_placebos.csv` in a separate directory and pass that directory to `calculate` in `analysis/hong_kong_renewals.py`. This implementation expects 12 projects and 2,000 placebo draws per contrast.

## 200-m grid covariates

The [public sample](data_public/02_built_environment_200m/grid_covariates_200m_public_sample.csv) contains 500 Auckland grid cells. Reviewers can access the street-environment atlas and additional grid data through the Zenodo preview link supplied to the journal by https://zenodo.org/records/20805360?preview=1&token=eyJhbGciOiJIUzUxMiIsImlhdCI6MTc4MjE3ODAxMywiZXhwIjoxNzk4NzYxNTk5fQ.eyJpZCI6IjhlOTA5MmY0LTIyODktNGExMS1hYjZmLWRiMmM0NDhkNzJjZSIsImRhdGEiOnt9LCJyYW5kb20iOiIzYTA1NzUxZmE1NzY1NDc4YTBiMzRkYzRjNGI0ZGZiOSJ9.nOQqTa9y-i3wfHBEcRII4puZMOA-NYpp0uFFCFwIhGyUOyN6Jn77gn-rX30LEP8ocLGFtpME5qgfQB93DRz3Kg. If the Zenodo link provided in the manuscript has expired, the same data package is available through this https://zenodo.org/records/20805360?preview=1&token=eyJhbGciOiJIUzUxMiIsImlhdCI6MTc5Njc1MTQ3OSwiZXhwIjoxODE0Mzk5OTk5fQ.eyJpZCI6IjU1NzQ5NGJiLTZiMTEtNDA2ZS04NTlkLTM0ODZlNjg3ODVhZiIsImRhdGEiOnt9LCJyYW5kb20iOiI0MTdmZGY0ZmY4NzE4MTg5ZTE0MDlkYTIxYTU0NjAxMSJ9.q7n922u_Afdns4eljnl4TKVy4BuDrPI2WX1TtPuT2X_M0dA1b6v_HDL9wnhPH7emhw9V9lyUiqWke37TDuN-5Q, valid until 30 June 2027.
