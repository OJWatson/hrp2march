# Validation

The checks of the twin against a bank of hrp2malaRia runs. Run the scripts in order from the package root. The article
`vignettes/articles/validation.Rmd` reads the saved results and runs no model.

Scripts, in run order:

- `01_submit_bank.R` builds the bank's settings and submits one hipercow task per setting and seed (needs hipercow,
  hrp2malaRia and the Malaria share).
- `02_pull_bank.R` reports the tasks' status and collects the finished runs.
- `03_twin.R` runs the twin (install the package first) at every bank setting, and the checks on the twin itself.
- `04_compare.R` scores the twin against the IBM replicate band, claim by claim. It runs no model.

Files:

- `functions.R`: `run_bank()`, one bank run, sent to the cluster by `01_submit_bank.R`.
- `bank_settings.csv`: one row per bank setting.
- `bank_tasks.csv`: the cluster task of each setting and seed.
- `bank.rds`: the hrp2malaRia runs, one row per monthly storage time of each run.
- `twin.rds`: the twin's runs at the bank's settings, in the same format.
- `twin_checks.rds`: the checks on the twin itself.
- `claims.yml`: the claims register, each claim with its criterion and status.
- `points.csv`: one row per scored point, with the IBM band, the twin's value and the verdict.
- `results.csv`: one row per claim, with the measured value, status and pooled bias.
