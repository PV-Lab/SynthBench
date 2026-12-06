# SynthBench

SynthBench screens ternary inorganic compositions with six rule-based filters (R1-R6). This repository contains the filter library, an experimental retrospective workflow, and an MP-scale evaluation workflow. The MP-scale runner currently evaluates R1-R3; R4-R6 are evaluated in the experimental retrospective, not in `run_mp_scale.py`.

## Repository Layout

```text
synthbench/
|-- analysis_scripts/                 # Reports, figures, comparisons, reference builders
|   `-- README.md                     # Inventory of analysis utilities
|-- coordination_number_calculator/  # Polymorph download and coordination analysis
|   |-- README.md
|   `-- WORKFLOW_DIAGRAMS.md
|-- data/                             # Filter inputs and reusable reference datasets
|-- output_data/                      # Generated evaluation tables, reports, and figures
|   `-- README.md
|-- synthbench/                       # Importable R1-R6 filter library
|-- tests/                            # Filter and regression tests
|-- run_experimental.py               # Experimental retrospective runner
|-- run_experimental_crystalnn.py     # Optional CrystalNN comparison
|-- run_mp_scale.py                   # MP-scale R1-R3 evaluator
|-- run_tests.py                      # Lightweight test runner
|-- requirements.txt                  # Python dependencies
|-- README.md                         # Project guide and repository map
|-- REPRODUCE_FROM_MANUSCRIPT.md      # Reproduction instructions
`-- LICENSE
```

| Path | Purpose |
|---|---|
| `synthbench/` | Importable filter library (R1-R6), formula/site helpers, reference datasets, and tabulated radii/electronegativity values. |
| `coordination_number_calculator/` | MP structure download, cached-structure coordination analysis, polymorph JSON generation, and coordination workflow diagrams. See its [README](coordination_number_calculator/README.md). |
| `analysis_scripts/` | Plotting, reporting, reference-table construction, and comparison utilities. See its [README](analysis_scripts/README.md). |
| `data/` | Inputs consumed by filters and workflows: candidate parquet, reference tables, and (locally generated) polymorph JSON references. |
| `output_data/` | Generated experimental and MP-scale CSVs, reports, figures, and audit outputs. Generated files are ignored by Git; the folder README is tracked. |
| `tests/` | Automated unit, behavior, and pinned-result tests. |

### Root Files

| File | Purpose |
|---|---|
| `run_experimental.py` | Runs the 41-compound leave-one-out retrospective using R1-R6. |
| `run_experimental_crystalnn.py` | Optional experimental comparison using coordination numbers transferred from the CrystalNN platform data. |
| `run_mp_scale.py` | Evaluates the MP ternary candidate population with R1-R3; R2/R3 use ICSD-positive polymorph references. |
| `run_tests.py` | Runs the project test suite without requiring pytest. |
| `requirements.txt` | Core Python dependencies. MP structure download also requires `mp-api`; see the coordination calculator README. |
| `LICENSE` | MIT license. |
| `.gitignore` | Excludes generated results, caches, and large local datasets. |
| `REPRODUCE_FROM_MANUSCRIPT.md` | Reproduction commands and required local datasets. |
| `CLEANUP_NOTES.md` | Notes on cleanup and repository organization. |

## Tests

From the repository root, run:

```powershell
python run_tests.py
```

The suite currently contains 29 tests. It covers the six filter behaviors, radius lookup and fallback policies, R2 reference handling, and pinned experimental/reference expectations. It does not download MP structures or require a Materials Project API key.

## Reference Files

Filter inputs and reusable reference datasets live in `data/`. Generated does not necessarily mean output-only: a generated reference belongs in `data/` when later filter runs consume it as an input.

| Reference | Used by | Where it comes from / how to create it |
|---|---|---|
| `data/mp_with_icsd_labels_20260110_cleaned.parquet` | MP-scale candidate population and ICSD ground-truth labels; also polymorph download input | Materials Project snapshot prepared for this project. It is a local input and is not rebuilt by the filter code. |
| `data/class_stoich_reference_formula_order.csv` | Default MP-scale R1 reference | Build from the cleaned parquet with `python analysis_scripts/build_class_stoich_reference.py --parquet data/mp_with_icsd_labels_20260110_cleaned.parquet --out data/class_stoich_reference_formula_order.csv`. This is a class-specific ICSD-positive stoichiometry reference. |
| `data/icsd_polymorph_reference_json_v2/` | Default MP-scale R2/R3 reference pool; contains ICSD-positive formula records with polymorph-level coordination | Generate locally with the downloader and analyzer in `coordination_number_calculator/`. The data are large and are not included in Git. See that folder's README for API-key setup, cache, bounds, and resume behavior. |
| `data/ionic_radii.csv` | The only ionic radius table: R2 and R4-R6 in every runner, via `synthbench/filters/data_tables.py` | One row per ion and coordination number, each with a `source` link and a `reference` citation. Shannon (1976) values come from the [Imperial College database](http://abulafia.mt.ic.ac.uk/shannon/radius.php). Ions Shannon does not list come from the literature: Sn²⁺ at CN 3, 4, 6, 8, 12 from J. Phys. Chem. Solids 171, 110992 (2022) ([doi:10.1016/j.jpcs.2022.110992](https://doi.org/10.1016/j.jpcs.2022.110992)). Add new values as rows with their source. `python analysis_scripts/compare_shannon_table.py` (network access needed) audits the Shannon rows against a fresh download and writes the download and a comparison to `output_data/`; it never edits this file. |
| `data/LITmp_AlkPnX.csv` | Legacy reference, not used by the pipeline: optional `run_experimental.py --reference LITmp_AlkPnX` and `run_mp_scale.py --r1-reference litmp`. Its 44 fluoride formulas read "R" instead of "F". | Canonical 102-compound reference. Rebuild from an appropriate MP snapshot with `python analysis_scripts/build_LITmp_AlkPnX.py --mp-snapshot PATH_TO_MP_PARQUET --out data/LITmp_AlkPnX.csv`. |
| `LIT78` in `synthbench/datasets.py` | Optional legacy experimental reference (`--reference LIT78`) | Embedded legacy reference data; no generation step. |
| `EXP41` in `synthbench/datasets.py` | Experimental retrospective candidates and observed outcomes | Embedded experimental dataset; no generation step. |
| `data/class_stoich_reference.csv`, `data/class_stoich_reference_ABC*.csv`, `data/icsd_compound_reference_ABC*.csv`, and `data/coordination_reference_*.csv` | Legacy comparisons, coordination studies, or generic reference construction | Historical/alternative tables. They are not the default MP-scale R1/R2/R3 references unless an explicit command selects them. Regenerate only for the corresponding comparison or builder workflow. |

The polymorph JSON database and raw MP structure cache are local regenerated data. To recreate the JSON reference, set `MP_API_KEY` in the current shell, run `coordination_number_calculator/download_structures.py`, then run `coordination_number_calculator/analyze_coordination.py` with the desired atom-count range and output directory. Use a sampled parquet or `--limit` for a small test; do not point a test run at the production output directory.

## Experimental Retrospective

Run the 41-compound leave-one-out analysis:

```powershell
python run_experimental.py
```

R1-R3 use the same reference and rules as the database-scale evaluation (`run_mp_scale_extended.py`): the ICSD-positive halides of `data/extended_ternaries.csv`, one reference per polymorph with its coordination numbers from `data/icsd_polymorph_reference_json_v2/`, and the strict site-based rules of `synthbench/filters/site_based.py`. Each compound's own formula is left out of every reference. R4-R6 use fixed thresholds and no references. `--skip-analysis` writes the result CSVs without the automatic Markdown summary and Figure 3 redraw. The older `--reference LITmp_AlkPnX` and `--reference LIT78` pools remain available but are no longer used by the pipeline.

Default outputs in `output_data/exp41_icsddb/`:

- `exp41_icsddb_LOO_all_HR.csv`: all seven HR settings for all 41 experimental compounds.
- `exp41_icsddb_LOO_HR10pct.csv`: the HR=10% subset used for the summary.
- `experimental_results_analysis.md`: summary of filter performance.
- `Figure3_redraw.pdf` and `Figure3_redraw.png`: experimental retrospective figure.

`run_experimental_crystalnn.py` is a separate optional comparison. It uses `data/coordination_platform_102.csv` and writes to `output_data/exp41_crystalnn/` by default.

## MP-Scale Evaluation

The MP-scale runner uses the full cleaned ternary parquet as candidates. The ICSD-positive/negative column is the evaluation label. R1 uses the class-specific stoichiometry CSV by default; R2/R3 reference pools are built from the ICSD-positive polymorph JSONs, grouped by chemistry class. Each reference polymorph contributes its coordination numbers to R2; a candidate compound passes R2 or R3 when at least one of its polymorph variants passes. Compounds without guessed oxidation states have R1 recorded and R2/R3 marked unevaluated.

Run the production evaluation:

```powershell
python run_mp_scale.py --hr 10
```

Common options:

- `--validate`: first rerun the independent experimental validation; abort MP evaluation if it fails.
- `--max-rows N`: evaluate only the first N parquet rows for a smoke test.
- `--r1-reference class-stoich`: default class-specific R1 reference; use `--r1-reference litmp` for the legacy LITmp stoichiometry reference.
- `--match any|mean`: R2/R3 site-matching policy; default `any`.
- `--regime strict|loose`: reference chemistry restrictions; default `strict`.
- `--out-dir PATH`: choose a result directory. Existing result directories are preserved and a timestamped sibling is created.
- `--skip-figures`: do not automatically generate Figure 4.

Default outputs in a new `output_data/mp_scale_results/` run directory:

- `mp_eval_per_row.csv`: one row per ternary candidate, including ICSD label, energy above hull, oxidation states, R1/R2/R3, and R1∩R2∩R3.
- `ox_cache.json`: resumable formula-to-oxidation-state guesses.
- `Figure4_redraw.pdf` and `Figure4_redraw.png`: generated unless `--skip-figures` is used.

For additional reports, use the generated CSV explicitly, for example:

```powershell
python analysis_scripts/analyze_mp_scale_results.py --csv output_data/mp_scale_results/mp_eval_per_row.csv --out output_data/mp_scale_results/mp_scale_analysis.md
python analysis_scripts/analyze_mp_scale_results.py --csv output_data/mp_scale_results/mp_eval_per_row.csv --ehull 0.001 --out output_data/mp_scale_results/mp_scale_analysis_stable.md
```

## Filters

| ID | Filter | Decision rule |
|---|---|---|
| R1 | Stoichiometry | Exact stoichiometry match to the selected reference. |
| R2 | Ionic radii | Per-site Shannon-radius comparison within HR%; R2 supports reference coordination numbers and polymorph variants. |
| R3 | Electronegativity | Per-site Pauling electronegativity comparison within HR%. |
| R4 | Octahedral factor | $0.414 \le r_B/r_X \le 0.732$. |
| R5 | Goldschmidt tolerance | ABX3 only; $0.80 \le t \le 1.00$. |
| R6 | Bartel tau | ABX3 and calibrated A/X chemistry only; pass when $\tau < 4.18$. |

HR% applies to R2 and R3. It does not widen R1 or the geometric thresholds in R4-R6. The MP-scale runner currently evaluates R1-R3; the experimental runner evaluates R1-R6.
