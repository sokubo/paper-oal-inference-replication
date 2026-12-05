# analysis/ — scripts, run order and number map (paper 3, version 1.6)

Paper: *Inference after Thresholded Outcome-Based Confounder Selection under Confounder–Instrument
Separation* (version 1.6). All scripts are run from this directory and write to `output/`.

This snapshot holds the scripts of version 1.6 and the outputs they produced. The scripts and
outputs of the earlier manuscript versions are in the Git history (tag `paper-v1.2`); the top-level
`README.md` lists what changed since that tag. The section and table labels below (`tbl-…`,
`fig-…`) are the labels of the manuscript source; `make_paper_tables5.py` prints the tables under
the same labels. Table numbers written inside the scripts and their outputs are not those of this
version of the paper: `bound_tables.R` numbers its own two tables (`tbl-bound` and `tbl-rmis`), and
`convergence_table5.R` heads `convergence5_table.md` with the number that `tbl-conv` had in
version 1.2 (Table 11).

## Environment of the shipped outputs
The author's Mac (Apple silicon, macOS, 12 cores): R 4.6.0, glmnet 5.0, ctmle 0.1.2, tmle 2.1.1,
SuperLearner 2.0-41, ggplot2 4.0.3 (`output/sessionInfo_v16c.txt`, written after the runs of
2026-11-29). The battery took 91.6 minutes and the units check 127.0 minutes on that machine
(`output/battery5_run_mac_v16b.log`, `output/units5_run_mac_v16b.log`). The quadrature tables
(`output/bound_tables*`) are from R 4.3.3 in a Linux container; a rerun on the Mac agreed with them
within 1.2e-12 in the release check of `paper-v1.2`, and the release check of this version repeats the
comparison (`RELEASE_CHECK.md`). Packages: glmnet, parallel (every simulation script), MASS
(generalized inverses), ctmle (the C-TMLE arm of the battery), statmod (`bound_tables.R`,
`cell3_limit5.R`), ggplot2 (the two figure scripts). Python 3 with `pandas` for `make_paper_tables5.py`; `example_A1.py` uses the
standard library only (exact rational arithmetic). Check before running:
```sh
Rscript -e 'for (p in c("glmnet","MASS","statmod","ggplot2","ctmle")) cat(p, if (requireNamespace(p, quietly=TRUE)) "ok" else "MISSING", "\n")'
python3 -c 'import pandas; print("pandas", pandas.__version__)'
```

## Run order
| Step | Command | Produces (in `output/`) | Used in |
|---|---|---|---|
| 1 | `Rscript sim_battery5.R 500 300 500 <cores>` | `battery5_table.csv`, `battery5_selection.csv`, `battery5_summary.txt`, `ctmle5_errors.txt` | Section 2 (the coverages at the unit of the battery), Section 4 (`tbl-battery` and the three findings), Web Appendix C (`tbl-appC1`, `tbl-appC1b`, `tbl-appC2`, `tbl-widened`, `tbl-arm`), Web Appendix D (coverages of RY-OBS v2) |
| 2 | `touch output/units5_errors.txt output/units5_arm_errors.txt`; `Rscript units_check5.R 500 300 <cores>` | `units5_table.csv`, `units5_selection.csv`, `units5_summary.txt`, `units5_battery_check.txt`, `units5_errors.txt`, `units5_arm_errors.txt` | Section 2 (`fig-demo`), Section 4 (the published-rule rows of `tbl-battery`, `fig-units`), Web Appendix C (`tbl-units-cov`, `tbl-units-set`, `tbl-units-rmse`, `tbl-units-std`) |
| 3 | `Rscript apply_realdata3.R` | `applications3_table.csv/.txt`, `applications3_diffs.csv`, `applications3_splits.csv`, `applications3_trim01.csv`, `applications3_selection.csv`, `applications3_pool.txt`, `applications3_overlap.txt` | Section 5 (`tbl-apps`, `tbl-ks`, the paired differences, the five fold splits, the clipping sensitivity) |
| 4 | `Rscript apply_units3.R` | `units3_rhc_table.csv`, `units3_rhc.txt`, `units3_rhc_check.txt` | Section 5 (length of stay in hours, days and weeks), Web Appendix C (`tbl-units-rhc`) |
| 5 | `Rscript convergence_check5.R 25 10 <cores>`; `Rscript convergence_table5.R` | `convergence5_check.csv/.txt`, `convergence5_check_fits.csv`; `convergence5_table.md` (the rows of `tbl-conv` and the figures of its paragraph, each tied to its source column) | Web Appendix C (`tbl-conv`) |
| 6 | `Rscript ry_target_check5.R 100 <cores>` | `ry5_target_check.csv/.txt` | Web Appendix D (100 replications; the second argument is the number of cores and does not affect the results) |
| 7 | `Rscript a3prime_example.R` | `a3prime_example.txt` | Section 3, the example after Corollary 2 |
| 8 | `Rscript cell3_limit5.R` | `cell3_limit5.csv/.txt` | Section 4 and Web Appendix C: the limit of Corollary 1′ in cell III |
| 9 | `Rscript bound_tables.R` | `bound_tables_bias.csv`, `bound_tables_rmis.csv`, `bound_tables.txt` | Web Appendix B (`tbl-bound`, `tbl-rmis`) |
| 10 | `Rscript fig_demo5.R`; `Rscript fig_units5.R` | `fig1_demo.png`, `fig2_units.png` (copied to `../figures/`) | `fig-demo`, `fig-units` |
| 11 | `python3 example_A1.py` | printed | Web Appendix B, Example A1 |
| 12 | `python3 make_paper_tables5.py [table label ...]` | printed: the tables of Sections 4 and 5 and of Web Appendix C, computed from the outputs above | every table that carries simulation or application numbers |

Steps 2 and 4 need the outputs of steps 1 and 3 to make their comparisons; steps 5 and 6 read
`sim_battery5.R`; step 10 needs step 2; step 12 needs steps 1 to 5. Steps 7 to 9 and 11 stand alone.

**Seeds and cores.** Per-replication seeds are `1000 * seed_cell + r`, so the results do not depend
on the number of cores.

**Checkpoints.** `sim_battery5.R` and `units_check5.R` store finished cells in
`output/battery5_cells_<md5-8>/` and `output/units5_cells_<md5-8>/` (not shipped), where `<md5-8>`
is the start of the MD5 of the script, and resume from them after an interruption. Delete the
folder to force a fresh run.

**Do not edit `sim_battery5.R` or `apply_realdata3.R`.** `units_check5.R` evaluates the functions of
`sim_battery5.R` and stops unless its MD5 is `48f0b40784c188ac9d0d050e9ce5202d`; `apply_units3.R`
does the same with `apply_realdata3.R` (`f642b417c8e66cb6b39d82bf9d82bfa2`). This is what makes the
rows of the units check with `c = 1` reproduce the battery, and the rows in days reproduce the
application: `units5_battery_check.txt` (924 table values and 220 selection values, none differs)
and `units3_rhc_check.txt` (20 values, none differs) record the comparison.

**Comments in the scripts** name the author's working notes (`V16_PLAN.md`, `RUN_V16*_ON_MAC.md`,
`scrutiny1124/…`). Those notes are not part of the archive; what they decided is stated in the
script headers and in the paper.

## Files in `output/` that the sequence does not regenerate
`sessionInfo_v16c.txt` (the environment of the shipped outputs), `battery5_run_mac_v16b.log`,
`units5_run_mac_v16b.log`, `applications3_run_mac_v16b.log`, `units3_rhc_run_mac_v16b.log` and
`convergence5_run_mac.log` (console logs of the runs that produced the shipped outputs).

## Labels
| In the scripts and CSVs | In the paper |
|---|---|
| `out_thr`, `out_bic` | OBS-thr, OBS-bic |
| `out_thr_arm` | the thresholded rule with arm-specific pilots (Web Appendix C) |
| `oal_fix`; `oads_thr`, `oads_bic` | the fixed-tuning OAL arm alone; its unions with the thresholded and BIC-lasso arms, computed to document that the OAL arm adds nothing (Remark A4) |
| `oal_wamd`, `oal_ipw` | naive OAL (γ = 2, wAMD tuning) with AIPW and with Hájek IPW |
| `oal_se`, `oal_se_ipw` | the published tuning rule of OAL with AIPW and with Hájek IPW (units check) |
| suffix `_std` | the same selection with Y standardized before selection (units check) |
| `goal_ipw` | OAL-EN, an adaptive-weighted elastic-net variant of naive OAL |
| `bch`; `ols_pds` | BCH double selection with AIPW; post-double-selection least squares |
| `ols_full`, `ols_obs`, `oracle_ols` | least squares on all covariates, on the OBS-thr set, on the oracle set (classical SE in `se_emp`, HC3 in `se_stk`) |
| `ry2` | RY-OBS v2 (Web Appendix D) |
| `ctmle` | C-TMLE (package `ctmle`) |

## Failure policy and diagnostics
A replication counts as a failure for an arm only when its estimate or standard error is nonfinite
(`n_fail` in `battery5_table.csv`). The first C-TMLE error messages are kept in
`ctmle5_errors.txt`. In the units check, a replication lost as a whole would be recorded in
`units5_errors.txt` (empty in the shipped run) and a single arm that fails at a single scale in
`units5_arm_errors.txt` (the arm is `NA` there; the reading rules of Web Appendix C leave out a
combination with failures in more than 5 percent of the replications). These files keep only the
first messages (200 lines for single arms, 20 for whole replications), so which messages they hold
and in what order depends on the scheduling of the parallel workers; a rerun can differ in these
files without any result differing. The messages are in the language of the R session that produced
them (Japanese in the shipped files). Logistic refits that stop at `glm.fit`'s
iteration limit, aliased coefficients and generalized-inverse fallbacks are not failures under this
definition; `convergence_check5.R` reports them arm by arm for a fixed subset of replications
(`tbl-conv`).

## Data
`apply_realdata3.R` reads the public SUPPORT/RHC file `rhc_full.rda` (Connors et al. 1996;
n = 5,735), looked up under `data/`, `../data/` and the author's project tree (`DATA_PATH` at the
top of the script). No other data file is needed.
