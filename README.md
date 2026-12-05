# Replication archive: Inference after Thresholded Outcome-Based Confounder Selection under Confounder-Instrument Separation

Code and (public) data to reproduce the tables and figures of the paper.
Preprint: arXiv:XXXX.XXXXX (to be filled at posting). Author: Shoki Okubo (Toyo University).

## Contents
- analysis
- analysis/output
- data
- figures

`FILE_MANIFEST.txt` lists every file in this snapshot except itself, the `.git` history and the
release-check records (`RELEASE_CHECK*`), which are written after the manifest.

## Checked commit and release record
Computational commit checked against the manuscript: `a7c9a6413023fb69bf296b50b83d43d6f99b9900` — see `RELEASE_CHECK.md` (with `RELEASE_CHECK_run.log` and `RELEASE_CHECK_sessionInfo.txt` when a clean-copy run was made). Later commits change documentation and the release record only — `git diff --stat a7c9a6413023fb69bf296b50b83d43d6f99b9900 HEAD` lists them — so the scripts, data and outputs are those of the checked commit; after any change to code or outputs the release check is rerun and this line is regenerated.
Tag matching the posted preprint version: to be added at posting (`arxiv-<id>v<n>`).

## How to run
1. Install R (>= 4.1) and the packages pinned in `analysis/README.md` (the install command is given under "Quick start" below).
2. Run the scripts in each folder in the order given by their headers; outputs are written to `output/`.
   Where the folder contains its own `analysis/README.md`, that file is the authoritative
   description: execution order, which scripts generate results and which collect them, the
   environment of the shipped outputs and runtimes, and the map from every table, figure and
   script-produced number to a script and an output file. Where a `stage_figures.sh` is present,
   run it as `bash stage_figures.sh figures` from this folder (or `bash ../stage_figures.sh <dest>`
   from `analysis/`): it copies the manuscript figures from the outputs to `figures/`; the PDF
   build itself (Quarto) is not part of the numerical reproduction.
3. The application uses the public RHC data included in `data/` (rhc_full.rda; `apply_realdata3.R` looks for it under `data/` relative to `analysis/` as well as in the author's project tree); the simulations generate their own data. No licensed microdata are included.

## Quick start (paper 3, version 1.6)
CRAN packages: glmnet, MASS, statmod, ggplot2, ctmle; Python 3 with `pandas` for `make_paper_tables5.py`,
and the standard library only for the exact-arithmetic check `example_A1.py`. All scripts run from
`analysis/` and write to `analysis/output/`. Check the dependencies before running:
```sh
Rscript -e 'for (p in c("glmnet","MASS","statmod","ggplot2","ctmle")) cat(p, if (requireNamespace(p, quietly=TRUE)) "ok" else "MISSING", "\n")'
python3 -c 'import pandas; print("pandas", pandas.__version__)'
```
The sequence that produced the shipped outputs (per-replication seeds make the results independent
of the number of cores; on the author's 12-core Mac the battery took 91.6 minutes and the units
check 127.0 minutes):
```sh
cd analysis
Rscript sim_battery5.R 500 300 500 <cores>                                   # Section 4 and Web Appendix C: the battery
touch output/units5_errors.txt output/units5_arm_errors.txt
Rscript units_check5.R 500 300 <cores>                                       # the units check (both figures); its c = 1 rows are compared with the battery
Rscript apply_realdata3.R && Rscript apply_units3.R                          # Section 5 (RHC); length of stay in hours, days and weeks
Rscript convergence_check5.R 25 10 <cores> && Rscript convergence_table5.R   # Web Appendix C: numerical diagnostics
Rscript ry_target_check5.R 100 <cores>                                       # Web Appendix D: target check (100 replications)
Rscript a3prime_example.R                                                    # the example after Corollary 2
Rscript cell3_limit5.R                                                       # the limit of Corollary 1' in cell III
Rscript bound_tables.R                                                       # Web Appendix B: quadrature tables
Rscript fig_demo5.R && Rscript fig_units5.R                                  # the two figures (copies in figures/)
python3 example_A1.py                                                        # Example A1 (exact rational arithmetic)
python3 make_paper_tables5.py                                                # prints the tables of the paper from the outputs
```
`sim_battery5.R` and `units_check5.R` write per-cell checkpoints to `output/battery5_cells_<md5-8>/`
and `output/units5_cells_<md5-8>/` (not shipped); delete them to force a fresh run. Do not edit
`sim_battery5.R` or `apply_realdata3.R`: `units_check5.R` and `apply_units3.R` check their MD5 and
stop otherwise. Labels: the scripts and CSVs use `out_thr`/`out_bic` for the arms called
OBS-thr/OBS-bic in the paper; `analysis/README.md` lists the others.
Tags: `paper-v1.6` is the snapshot of version 1.6 of the paper, `paper-v1.2` that of version 1.2.

## Changes since `paper-v1.2`
The scripts and outputs of version 1.2 remain available under the tag `paper-v1.2`. Version 1.6
changes the procedure and the experiments as follows.

- **Selection rule.** The outcome arm thresholds the t-statistics of the full least-squares pilot
  (classical standard errors) at sqrt(log n_tr). Earlier versions thresholded the raw slopes at
  log(n_tr)/sqrt(n_tr), which depends on the units of Y and of the covariates. The ridge pilot used
  when p > n_tr/3 is gone.
- **OBS is the thresholded outcome arm alone.** The fixed-tuning OAL arm of earlier versions is no
  longer part of the procedure. The scripts still compute it and its unions with the outcome arms
  (`oal_fix`, `oads_thr`, `oads_bic`) to document that it adds nothing (Remark A4 of the paper).
- **BIC-lasso variant.** The Gaussian criterion is n log(RSS/n) + df log n; earlier versions used
  RSS + df log n (the criterion with the error variance set to 1).
- **BCH double selection** follows Belloni, Chernozhukov and Hansen (2014): the outcome step is
  the lasso of Y on Z, united with the lasso of A on Z.
- **New in the battery** (`sim_battery5.R`): least-squares arms with classical and HC3 standard
  errors; cells HE and EM; the boundary sequence over kappa in {1.5, 1.0, 0.5, 0.25} and
  n in {500, 2000, 8000, 32000}; the widened intervals of Theorem 3 with the critical values
  1.96 + c_B and cv(c_B); the thresholded rule with arm-specific pilots (`out_thr_arm`).
- **New scripts.** `units_check5.R` and `apply_units3.R` (dependence of the practitioner OAL
  pipelines on the units of Y, with and without standardizing Y before selection), `fig_demo5.R`
  and `fig_units5.R` (the two figures), `a3prime_example.R`, `cell3_limit5.R`, and
  `make_paper_tables5.py` (in place of `make_tables4.R` and `make_paper_tables4.py`).
- **Application** (`apply_realdata3.R`): the same changes to the selection rules; least-squares
  arms; the widened interval and the smallest c_B at which it contains zero; the paired
  differences OBS-thr - BCH and OBS-thr - full set with their standard errors
  (`applications3_diffs.csv`).
- **Numerical diagnostics** (`convergence_check5.R`): the new column `ps_fitted01` counts refits
  whose training-sample fitted probabilities are numerically 0 or 1. Earlier versions described
  `glm.fit`'s boundary flag (`ps_boundary`) as recording this; that flag records that the
  iteratively reweighted least squares stepped back to the boundary of the parameter space.
- **Target check of Web Appendix D** (`ry_target_check5.R`): the projection target is computed
  from a population sample with the noise removed, which reduces its Monte Carlo error.
- **No longer in the snapshot.** The demonstration of Section 2 now uses cells I and II of the
  battery and the units check, so `undercoverage_demo.R` and `proposed_estimator.R` are gone. So
  are `weight_floor_check.R`, the earlier batteries (`sim_battery.R` to `sim_battery4.R`),
  `apply_realdata2.R`, `convergence_check.R`, `convergence_table.R`, `ry_target_check.R`, and
  `apply_401k.R` (optional in `paper-v1.2`; its output was not used in the paper).

## Citation
Okubo, S. (2026). Inference after Thresholded Outcome-Based Confounder Selection under Confounder-Instrument Separation. Working paper. arXiv:XXXX.XXXXX.
