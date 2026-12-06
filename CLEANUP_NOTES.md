# Cleanup Notes

This repository is a cleaned working copy based on the evolved local SynthBench
project. The upstream `Codes/SynthBench` folder and the original modified
workspace were left untouched.

## Removed or Corrected

- Removed the unused non-LOO experimental evaluation function; the supported
  retrospective uses leave-one-out.
- Removed unused `ref_label` parameters from the experimental LOO path.
- Removed unused imports from `run_experimental.py`.
- Removed the unused `maxlist` argument from the Figure 3 redraw label helper.
- Removed an unused Figure 4 chemistry-label constant and dead base-rate
  assignments.
- Removed temporary smoke-test CSVs from `data/`.
- Updated the obsolete R1 tolerance test to assert the implemented exact-match
  policy.
- Replaced reproduction instructions that described an older frozen-table and
  structure-input workflow.
- Grouped analysis/report/reference-generation utilities under
  `analysis_scripts/`; kept experimental and MP-scale runners at the repository
  root; routed generated evaluation outputs to `output_data/`. Filter-consumed
  datasets and references remain in `data/`.

- 2026-12-06: merged the ionic radius tables into one, `data/ionic_radii.csv`, with a
  `source` and `reference` for every row: Shannon (1976) via the Imperial College
  database, plus Sn2+ (CN 3, 4, 6, 8, 12) from J. Phys. Chem. Solids 171, 110992
  (2022). `compare_shannon_table.py` now only audits the table and writes its
  download to `output_data/`. The superseded `shannon_radii_abulafia.csv`,
  `shannon_radii_supplement.csv` and the unused, unsourced `shannon_ionic_radii.csv`
  were deleted on 2026-12-06 with the rest of `review_unused/`.
- 2026-12-06: `run_experimental.py` defaults to `--reference icsd-db`, the
  database-scale ICSD reference used by `run_mp_scale_extended.py`. LITmp_AlkPnX
  remains available; its formulas for all 44 fluorides read "R" instead of "F".

## Retained Intentionally

- Legacy and redraw figure scripts remain separate command-line tools because
  they produce distinct figure layouts/statistics useful for comparison.
- Removed the old non-resumable analyzer and duplicate `skip_large` entry
  point. The configurable, resumable analyzer and all API-backed polymorph and
  coordination builders now live under `coordination_number_calculator/`.
- Kept the combined API-builder CLI in that folder because the analyzer imports
  its ChemEnv/CrystalNN calculation helpers; the recommended workflow uses the
  separate downloader and resumable analyzer.
- Historical reference tables remain for reproducibility and comparison.
- The one-off 50-compound test parquet, raw cache and analyzed JSONs were first
  moved to `review_unused/test_artifacts/`, then deleted on 2026-12-06 with the
  rest of that folder.
- The raw MP structure cache and derived polymorph JSON are local/regenerable
  data; Git ignores them to avoid committing multi-gigabyte generated files.

## Validation

- `run_tests.py`: 29 tests passed after the radius lookup updates.
- Fixed-CN `run_experimental.py` LOO pipeline completed and generated its CSV,
  summary, and Figure 3 redraw in a temporary validation output directory.