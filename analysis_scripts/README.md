# Analysis Scripts

This folder contains data-analysis utilities, report generation, plotting tools, and scripts that construct inspectable reference tables. Primary workflow runners remain at the repository root: `run_experimental.py`, `run_experimental_crystalnn.py`, and `run_mp_scale.py`. Polymorph retrieval and coordination analysis are in `coordination_number_calculator/`.

## Contents

- `analyze_mp_scale_results.py`: Create a Markdown report from an MP-scale evaluation CSV.
- `build_class_stoich_reference.py`: Generate the class-specific ICSD-positive stoichiometry reference consumed by MP-scale R1. Its output belongs in `data/` because it is a filter input.
- `build_compound_reference.py`: Generate generic ICSD-positive A/B/C reference records for inspection or downstream analysis.
- `build_LITmp_AlkPnX.py`: Rebuild the canonical 102-compound LITmp reference from a specified MP parquet snapshot. Write its output to `data/` because filters use that table as input.
- `compare_experimental_references.py`: Compare the experimental retrospective with an alternate R1 stoichiometry reference.
- `compare_shannon_table.py`: Fetch/audit the Imperial Shannon table; the filter lookup source is written to `data/`, while the comparison report is written to `output_data/`.
- `fig3_confusion_ci_loo.py`, `fig3_redraw.py`: Plot experimental retrospective results.
- `fig4_mp_scale_confusion_ci_loo.py`, `fig4_redraw.py`, `plot_mp_scale_figures.py`: Plot MP-scale results.

Analysis products such as reports, figures, and evaluation CSVs should be written beneath `output_data/`. Tables or JSON datasets that are subsequently consumed as filter references belong in `data/`. Most scripts accept explicit input/output paths; see each script's `--help`.
