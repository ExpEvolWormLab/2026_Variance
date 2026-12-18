# Post-XGBoost upper area cutoff

Extract the archive into 2026_Variance. Run from that root on Linux. All scripts and derived outputs have distinct names. Existing noLarge scans may finish independently. Run the new preparation before the new scans.

1. Rscript code_filtered/tests/check_postXGB.R
2. Rscript code_filtered/00_Prepare_data_postXGB.R
3. Review output/postXGB_large_track_QC.tsv and output/postXGB_60_NGM.tsv. The latter is a subset for comparison only. output/postXGB_removed_large_tracks.tsv identifies removed rows. output/movie_size_traits_postXGB.tsv holds per-movie estimates.
4. For three concurrent traits on the full marker panel use the command below. For the pruned panel use Rscript code_filtered/04b_Mapping_final_pruned_populations_postXGB.R. The other 03b script is the serial alternative. Do not run both unpruned versions together.

```bash
nohup env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 Rscript code_filtered/03b_Mapping_unpruned_parallel_postXGB.R > output_03b_postXGB.txt 2>&1 &
```

The existing data_filtered/Raw_extracted_track_filtered.RData already contains XGBoost-retained phenotype tracks. Compute 1.5 times the unweighted median of finite positive area.F separately in each of these movies. Exclude all tracks at or above that cutoff once. Timing QC remains separate. Only finite positive areas with finite start times and finite positive persistence enter area summaries. Require at least two records. No morphology-based classification or extra small-track exclusion. The existing descriptive core summaries do not enter GWAS.

The bundled data_filtered/postXGB_reference.tsv derives from the preceding large_track_QC.tsv and the 60-movie list. It supplies experiment tokens, historical n_alive, input checks and comparisons only. Historical excluded counts never determine new exclusions. The script checks movie identities, counts and pre-trimming area means and variances. It does not require the old reference file.

Preparation uses data.table, AGHmatrix, vcfR, the original isotype tables, genotype RData, pruning01 VCF and the same original header as before (CEMEE_HEADER override). Mapping also needs GridLMM and the pruned scan reads pruning08. Keep the existing population fixed effect, date and phenotyped-line random intercepts and LOCO genomic effect. Log mean area, log among-track sample variance and log CV² use the same movies. The three scans produce 36 files ending in _postXGB.txt in each selected original GWAS output directory. 01a/01b use lme4 and ggplot2 with the previous seeds and 1,000 bootstraps. 02 is optional.

This changes only the area analysis in 2026_Variance. It leaves the original RData, XGBoost, Stan and earlier noLarge results unchanged. A relative threshold limits the upper tail and does not establish that excluded tracks are collisions.
