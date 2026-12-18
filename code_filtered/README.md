# CeMEE area mapping after XGBoost and large-track removal

Extract both folders at the root of 2026_Variance. The archive supplies code_filtered/ and one small reference table for data_filtered/. Keep the existing Raw_extracted_track_filtered.RData in data_filtered/. The RData, genotype files and original results are external inputs. The movie table contains project data and can stay local.

## Run from the repository root

```bash
Rscript code_filtered/tests/check_tracks.R
Rscript code_filtered/00_Prepare_data.R &&
Rscript code_filtered/04b_Mapping_final_pruned_populations.R
```

For the complete marker set use 03b_Mapping_final_populations.R instead of 04b. Each entry point uses the same model and runs 24 scans (2 traits x 2 environments x 6 chromosomes). No need to run both. Source files map_population.R and track_selection.R are loaded automatically. No Stan rerun or mixture fitting is required for these traits.

Use R with data.table, AGHmatrix, vcfR and GridLMM. Optional 01a/01b repeatability and 02 panel descriptions also use lme4 and ggplot2. The repeatability scripts bootstrap 1,000 times (seeds 18112026 and 12345). The GWAS sets seed 18122026 and uses one GridLMM worker. Script 00 requires the same RData/Genotype_info_Cemee.RData, data/removed_isotypes_Cemee_2025.txt, data/correspondance_isotypes.csv and plink_pruning/pruning01/CeMEE.pruned.0.1.vcf.gz as before. 04b also reads plink_pruning/pruning08/CeMEE.pruned.0.8.vcf.gz. The historical Stan header supplies identifiers and covariates only. Override its location with CEMEE_HEADER if necessary (see 00).

## Definition and checks

In the December 2026 production run, stage 3c flagged positive finite area.F at least 1.5 times the movie median positive finite area.F among transition-eligible tracks. That broader pool cannot be reconstructed from the post-XGBoost RData alone. Stage 3d recorded the number of these flags among retained phenotype tracks and their contribution to the area sum of squares around the retained mean. This release uses exactly that cohort and reference definition.

The bundled large_track_reference.tsv joins diagnostics/3d_score_agreement.tsv from track_QC_final.zip with diagnostics/movie_metadata.tsv from XGB_original_application_v2.zip by full file_id. It carries the original n_alive proxy, so the historical eligibility threshold is independent of the additional trimming. It is specific to this run (5,713 nonempty movies, 9,580,326 rows). Use it with this RData only.

Because the original rule was a single upper threshold, the flagged tracks are the largest n_large_retained positive finite area.F values per movie, assuming identical area measurements. The code checks the full movie set, track counts, unique worm IDs, boundary ties and archived large_ss_fraction. A mismatch stops the analysis. Consult the saved classification tables on the server if this happens. No nearest-threshold fallback is applied. These are reconstructed flags, not independent observations of collisions.

Expect 388,903 large exclusions before timing and finite-area QC. Exclude invalid area, invalid start time or nonpositive/invalid persistence, and require at least two usable tracks. Calculate the unweighted arithmetic mean of area.F (a per-track median) and its sample variance across those same tracks. No additional small-track threshold enters GWAS. The original weighted and core summaries remain descriptive only. Removing the upper tail changes the target variance and can attenuate genuine genetic variation. Compare with the prior estimates on matching movies.

## Mapping

Exclude N2 and require original n_alive >= 20. Require positive finite mean and variance jointly. Log and standardize each response within environment. The two mapped traits are ln_area.F and ln_var_area.F. No CV2, within-track variance, mixture traits or regression on the mean are mapped.

Fixed terms are logD, relative humidity, temperature, population and session. Random intercepts are recording date and phenotyped_line_ID (before isotype substitution). The separate genomic effect pop_label uses the representative genotype and the historical leave-one-chromosome-out VanRaden matrix divided by two. Population adjusts for population mean differences, so the SNP effect is estimated using residual variation after that adjustment. Strong differentiation among populations can reduce power. The model was specified in advance and has not been selected by comparing fit.

## Outputs

* RData/Preparatory_GLMM_noLarge.RData supplies all downstream scripts.
* output/large_track_QC.tsv records counts, archived density eligibility proxy and area statistics before and after trimming. output/removed_large_tracks.tsv identifies exclusions by file_id and worm. output/movie_size_traits_noLarge.tsv contains final per-movie traits.
* Existing GridLMM_results_mixed_perCHR_pruned_population/ (04b) and GridLMM_results_mixed_perCHR_population/ (03b) hold gwas_results_*_noLarge.txt, noLarge_movies_NGM.tsv, noLarge_movies_NaCl.tsv and noLarge_session.txt. Run directories are created only if missing. The filenames distinguish these analyses from earlier scans. Subsequent runs replace the same analysis files.
* Optional scripts 01a, 01b and 02 use output/noLarge_* and plots/noLarge_*. Repeatability uses the original phenotyped line random intercept, without a genomic relationship matrix. Script 02 preserves the previous descriptive PCA grouping. Check its visual boundary if the genotype panel changes.
