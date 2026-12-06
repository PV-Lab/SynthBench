# Reproducing SynthBench Analyses

This guide describes the current evolved workflow in this repository. It
supersedes older notes that used a frozen per-row table or treated the original
102-compound reference as the default for every filter.

## Experimental Retrospective

Run the 41-compound leave-one-out analysis against the database-scale ICSD
reference, the same reference and rules as the MP-scale evaluation below:

```powershell
python run_experimental.py
```

The command writes the all-HR and HR=10% CSV files, a Markdown summary, and
`Figure3_redraw.pdf`/`.png` into `output_data/exp41_icsddb/`. At HR=10%,
R1∩R2∩R3 gives precision 0.667, recall 0.800, F1 0.727; `run_mp_scale.py
--validate` checks this value. `make_paper_figures.py` runs the same step on the
freshly built candidate list. Ionic radii for every filter come from
`data/ionic_radii.csv`.

## MP-Scale Evaluation

The full cleaned MP parquet is the candidate population and supplies the
ICSD-positive/negative ground-truth labels. The ICSD-positive polymorph JSON
records supply R2/R3 references and their polymorph-specific effective
coordination numbers. R1 uses the class-specific formula-order stoichiometry
reference by default.

Required local inputs:

- `data/mp_with_icsd_labels_20260110_cleaned.parquet`
- `data/class_stoich_reference_formula_order.csv`
- `data/icsd_polymorph_reference_json_v2/`

The polymorph JSON directory and raw MP cache are large regenerated data and
are excluded from Git. Recreate the cache and analyze a selected atom-count
range with the tools grouped under `coordination_number_calculator/`:

```powershell
python coordination_number_calculator/download_structures.py --limit 5
python coordination_number_calculator/analyze_coordination.py --min-atoms 1 --max-atoms 80 `
	--out-dir data/icsd_polymorph_reference_json_1_80
```

Rerun the same command to resume. Each output folder records its cache path and
atom bounds in `analysis_manifest.json`; use a separate output directory when
you want a different range.

Run the production evaluation:

```powershell
python run_mp_scale.py --hr 10
```

Each run creates a new directory under `output_data/mp_scale_results/`. If that
directory name already exists, the runner creates a timestamped sibling instead
of overwriting the existing run. The output folder contains the per-candidate
CSV, oxidation-state cache, and Figure 4 redraw PDF/PNG. Use `--out-dir` to
choose a different folder, `--out` to choose the CSV filename, and
`--skip-figures` to omit automatic figure generation.

To reproduce the legacy R1 comparison, add `--r1-reference litmp`. The default
is `--r1-reference class-stoich`.

## Reports and Tests

Use the CSV from a specific run directory for follow-up reports:

```powershell
python analysis_scripts/analyze_mp_scale_results.py --csv output_data/mp_scale_results/mp_eval_per_row.csv --out output_data/mp_scale_results/mp_scale_analysis.md
python analysis_scripts/analyze_mp_scale_results.py --csv output_data/mp_scale_results/mp_eval_per_row.csv --ehull 0.001 --out output_data/mp_scale_results/mp_scale_analysis_stable.md
```

Run the test suite with:

```powershell
python run_tests.py
```