# Table 11 entries generated from output/convergence5_check.csv

Source run: convergence_check5.R  run on 2026-11-25 15:18; replications per cell: main 25, boundary 10; cores 12; 0.9 min

| Cell | Arm | Reps | Refits | Dim. | Iter. limit | Gen. inverse | Clipped (pct) | Max Δ estimate | Max Δ stacked SE | Coverage changes |
|---|---|---|---|---|---|---|---|---|---|---|
| II | full set | 25 | 125 | 51 | 42 | 5 | 79.3 | 0.560 | 0.113 | 0 |
| P2 | naive OAL selection + AIPW | 25 | 125 | 63.0 | 8 | 0 | 40.3 | 0.083 | 0.532 | 0 |
| other | all other 235 cell–arm pairs | 25 or 10 | 19,775 | 1.1–101 | 0 | 0 | — | — | — | — |

Prose figures (Web Appendix C, numerical diagnostics paragraph):
- total refits examined: 20,025 (column `fits`, summed)
- refits with aliased propensity / outcome coefficients: 0 / 0 (columns `ps_rankdef_fits`, `out_rankdef_fits`)
- refits with training fitted probabilities within 10 eps of 0 or 1: 73 (column `ps_fitted01`); glm.fit boundary flag: 0 (column `ps_boundary`)
  - II / full set: fitted 0/1 in 61 refits, boundary flag in 0
  - P1 / full set: fitted 0/1 in 2 refits, boundary flag in 0
  - P2 / naive OAL selection + AIPW: fitted 0/1 in 10 refits, boundary flag in 0
- refits that stopped at the iteration limit: 50 (column `ps_nonconv`, summed)
- generalized-inverse fallbacks: 5 (column `ginv_fits`, summed)
- II / full set: 42 non-converged refits in 16 of 25 replications, 5 generalized inverse(s), 79 percent clipped; max |Δ estimate| 0.560, max |Δ stacked SE| 0.113, coverage changes 0
- P2 / naive OAL selection + AIPW: 8 non-converged refits in 5 of 25 replications, 0 generalized inverse(s), 40 percent clipped; max |Δ estimate| 0.083, max |Δ stacked SE| 0.532, coverage changes 0

