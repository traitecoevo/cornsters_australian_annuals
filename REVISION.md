# Revision analyses in the targets pipeline (branch `revision-2026`)

The Ecology Letters resubmission (December 2026) was analysed with stand-alone scripts (`revision/00a`–`29` in the
private repository `australian_annuals_old_private`). This branch moves those analyses into the targets pipeline.
The submitted-version targets are unchanged; the revision targets are added alongside them.

## Layout

| File | Contents |
| --- | --- |
| `_targets_revision.R` | the revision targets (`revision_targets`), sourced by `_targets.R` and appended to its list |
| `R/revision_data.R` | life history, state-level status, grid climate, grid tables and model frames (was `revision/R/data.R`, step 1) |
| `R/revision_models.R` | main models, coefficient and fit tables, partial-residual figure, overdispersion, Moran's I (was `revision/R/models.R`, step 2) |
| `R/revision_sensitivity.R` | robustness checks of Appendix S2 (steps 4, 9, 10, 11, 13 b, 14, 28) |
| `R/revision_introduced.R` | native ranges, Fig. 6, residence time, domestic invaders (steps 00a–00c, 5, 7, 15, 16, 27) |
| `R/revision_figures.R` | main-text figures, Table 1, Appendix S1 figures and tables (steps 8, 12, 13 a and c, 22, 23, 25, 26) |
| `data/Wenk_2026_2.rds` | the revision's life-history scores (AusTraits dataset Wenk_2026_2; see below) |
| `migration/` | checks of this pipeline against the revision scripts' outputs, and build logs |

Outputs are written to `outputs/revision/` (main-text figures and Table 1 in `main/`, some Appendix figures in `si/`),
with the file names the revision scripts used, so the two can be compared file by file.

Build: `targets::tar_make()` builds everything; `targets::tar_make(names = tidyselect::starts_with("rev_"))` builds the
revision targets only. The slow steps are the spatial models (`rev_spatial_fit_frac`, about 10 min) and the
rarefaction (`rev_accumulation`, 10 workers).

## Life history: `data/Wenk_2026_2.rds`

The revision's life-history scores were built from the 2026 flora extractions (austraits.build branch
`flora-extractions-2026`), then Wenk_2025, then Wenk_2023, with the commonness rules agreed in December 2026
(`revision/R/data.R`, `rev_life_history_2026()`). They were written as the AusTraits dataset Wenk_2026_2 (step 24);
AusTraits was then built from that branch with Wenk_2026_2 added and the dataset extracted with
`traits.use::extract_dataset()` (step 29). That extract is `data/Wenk_2026_2.rds`; its `build_info$note` records the
branch and commit. The pipeline reads it instead of a local checkout of the branch.

`original_name` in the dataset holds the APC-accepted name used in the revision (six taxa have a different
`taxon_name` after the AusTraits taxonomy update), so the pipeline reads it by `original_name`. This reproduces the
revision's life-history table exactly (30,157 taxa).

`*.rds` is in `.gitignore`; committing the file needs `git add -f data/Wenk_2026_2.rds`.

## Differences from the revision scripts

1. **APC release.** This repository's `individuals_filtered` was built after commit b3e1b28, which makes every
   APCalign call honour the pinned APC release (`apc_version`, 2026-03-25). The revision scripts ran on a copy built
   before it, when `create_taxonomic_update_lookup()` used the newest release. The record tables differ by 35 of
   16.3 million records (4 species: *Eucosia umbrosa*, *Lachenalia flava*, *Polypogon maritimus*,
   *Symphyotrichum novi-belgii*); in the main model frame, 8 of 1,694 cells differ by one species. Model cells are the
   same in every coding (main: 885 native, 809 introduced).
2. **APCalign calls in the revision functions** now pass `resources = apc_resources()` rather than `version =`
   (which `create_taxonomic_update_lookup()` ignores). This changed nothing in the outputs.
3. **WorldClim layers.** The main pipeline's `worldclim_tifs` tracks the five layers it uses; the revision needs all 19,
   so `worldclim_tifs_all` tracks them (same download).
4. **Random-number streams.** targets sets a seed per target, so DHARMa's simulated dispersion ratios differ slightly
   from the scripts' runs.

## Not migrated

- Step 3 (GLS with exponential correlation), step 6 (phylogenetic MR-PMM) and step 17 (facultative-annual niche
  statistics): not reported in the resubmission (spatial sensitivity is step 11; phylogeny is handled by the
  within-family models, step 10; Fig. S24 is step 26).
- Steps 18–21 and 24 (building the life-history scores from the flora extractions, the stem-annual text search, and
  comparisons with Wenk_2023): these produced Wenk_2026_2, which the pipeline now reads as data.
- Step 29 (building AusTraits from the branch): produced `data/Wenk_2026_2.rds`.
- The accessibility-shaded SI figures of step 13 (c), not used in the resubmission (main-text Fig. 5 shows richness
  against climate shaded by accessibility).

## Validation

`migration/validate_phase1.R` (data layer) and `migration/validate_outputs.R` (every CSV in `outputs/revision/`
against the revision scripts' copy).
