# R analysis requirements

The public refit of Fig. 4a runs with R and mgcv. The coefficient comparison was also verified using R 4.5.2 with mgcv 1.9-3.

```sh
Rscript -e "install.packages('mgcv', repos='https://cloud.r-project.org')"
```

The [study model guide](../model/README.md) lists the packages and prepared inputs used by the full-data drivers. The [Fig. 4 guide](../Figure_code/Fig4_forestplot_sensitive_plot/README.md) gives the environment used for the separate panel-a refit. Python plotting dependencies are in [environment.yml](environment.yml).
