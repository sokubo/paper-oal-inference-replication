# Release check — paper-oal-inference-replication

Date: 2026-12-05T13:17:07Z. Snapshot downloaded anonymously (no credentials, no gh CLI) from `https://codeload.github.com/sokubo/paper-oal-inference-replication/tar.gz/main`.

- ref: `main`; commit: `a7c9a6413023fb69bf296b50b83d43d6f99b9900`
- archive SHA-256: `5e0fbbb52022aca564731fc1912b3e807b50acdb680436dac2f8bfd2d964b462`
- files in snapshot (excluding FILE_MANIFEST.txt and RELEASE_CHECK*): 62; listed in FILE_MANIFEST.txt: 62; missing from snapshot: 0; not listed in manifest: 0
- clean run: documented sequence executed in a clean copy with shipped outputs set aside (13300s); log and sessionInfo kept; comparison below
- staged figures: 2 figures drawn in the clean run (analysis/output/*.png); byte-identical to the shipped figures/: 2

## Environment of the clean run

```
R version 4.6.0 (2026-04-24)
Platform: aarch64-apple-darwin23
Running under: macOS 27.0.1

Matrix products: default
BLAS:   /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.0.dylib 
LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1

locale:
[1] ja_JP.UTF-8/ja_JP.UTF-8/ja_JP.UTF-8/C/ja_JP.UTF-8/ja_JP.UTF-8

time zone: Asia/Tokyo
```

## Regenerated vs shipped outputs

```
                                 file
         analysis/a3prime_example.txt
     analysis/applications3_diffs.csv
   analysis/applications3_overlap.txt
      analysis/applications3_pool.txt
 analysis/applications3_selection.csv
    analysis/applications3_splits.csv
     analysis/applications3_table.csv
     analysis/applications3_table.txt
    analysis/applications3_trim01.csv
      analysis/battery5_selection.csv
        analysis/battery5_summary.txt
          analysis/battery5_table.csv
       analysis/bound_tables_bias.csv
       analysis/bound_tables_rmis.csv
            analysis/bound_tables.txt
            analysis/cell3_limit5.csv
            analysis/cell3_limit5.txt
 analysis/convergence5_check_fits.csv
      analysis/convergence5_check.csv
      analysis/convergence5_check.txt
       analysis/convergence5_table.md
           analysis/ctmle5_errors.txt
        analysis/ry5_target_check.csv
        analysis/ry5_target_check.txt
        analysis/units3_rhc_check.txt
        analysis/units3_rhc_table.csv
              analysis/units3_rhc.txt
       analysis/units5_arm_errors.txt
    analysis/units5_battery_check.txt
           analysis/units5_errors.txt
        analysis/units5_selection.csv
          analysis/units5_summary.txt
            analysis/units5_table.csv
        analysis/sessionInfo_v16c.txt
                                           status max_abs_diff
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                               numeric difference 1.012523e-13
                               numeric difference 1.136008e-12
                               numeric difference 1.182327e-14
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
 error-message record differs (worker scheduling)           NA
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                                        identical 0.000000e+00
                      shipped but not regenerated           NA

files compared: 34; identical: 29; numeric difference: 3 (max 1.14e-12); other: 2
```
