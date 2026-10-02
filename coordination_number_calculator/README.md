# Coordination Number Calculator

This folder contains the structure retrieval and coordination-analysis tools, including the polymorph workflow and earlier reference builders. Raw structure caches and generated polymorph JSON references live under repository `data/`; those JSON references are subsequently consumed as filter inputs.

The recommended polymorph workflow is `download_structures.py` followed by `analyze_coordination.py`. `build_polymorph_reference.py` is retained as a legacy combined retrieval-and-analysis command and as the shared coordination-helper module used by the resumable analyzer.

## Requirements

Install the repository requirements into the Python environment you intend to use:

```powershell
python -m pip install -r requirements.txt
```

Retrieval requires a Materials Project API key. Set it in the same PowerShell window used to start the downloader; do not put the key in a script or commit it:

```powershell
$env:MP_API_KEY = "YOUR_MATERIALS_PROJECT_API_KEY"
```

## 1. Download Structures

From the repository root, run:

```powershell
python coordination_number_calculator/download_structures.py
```

This reads `data/mp_with_icsd_labels_20260110_cleaned.parquet`, selects ICSD-positive ternary records, and caches one raw structure JSON per MP material ID under `data/mp_polymorph_cache/`. Existing cache entries are reused. Use `--fresh` to fetch them again, or `--limit N` for a small retrieval test. The downloader also accepts `--parquet`, `--cache-dir`, `--batch-size`, and `--retries`.

## 2. Analyze a Structure-Size Range

Choose minimum and maximum **unit-cell atom counts**. For example, to analyze structures containing 1 through 80 sites:

```powershell
python coordination_number_calculator/analyze_coordination.py `
  --min-atoms 1 `
  --max-atoms 80 `
  --out-dir "data\icsd_polymorph_reference_json_1_80"
```

The analyzer runs ChemEnv MultiWeights and CrystalNN independently, records method parameters and warnings, and chooses the effective coordination data. Per-site `radius_options` follow the same policy as R2: an exact table entry gives one option with `status: exact`; an unlisted but known CN gives its nearest-CN table entry with `status: nearest_cn`; an unavailable CN lists every radius for that element and oxidation state with `status: all_cns`. Results are one JSON per reduced formula, with MP polymorph records nested inside.

The output directory gets an `analysis_manifest.json` recording the cache path and atom bounds. To resume after interruption, rerun the same command with the same cache, output directory, and bounds. Completed MP material IDs are skipped. Use a different output directory for a different atom range; the manifest rejects incompatible settings to prevent ranges from being mixed. `--fresh` is allowed only with an empty output directory. `--material-id mp-579560` can be added to analyze one cached structure for a test.

## Outputs

- Raw downloaded structures: `data/mp_polymorph_cache/mp-<material-id>.json`
- Analyzed database: the directory supplied with `--out-dir`
- Run settings and checkpoint counts: `<out-dir>/analysis_manifest.json`

Each analyzed polymorph stores symmetry, energy above hull, band gap, oxidation-state guesses, ChemEnv, CrystalNN, effective coordination selection, Shannon radii, and calculation metadata. A CN or radius warning is retained in the JSON rather than silently discarded.

## File Inventory

- `analyze_coordination.py`: Analyzes cached MP structures with ChemEnv and CrystalNN, applies atom-count bounds, and writes resumable polymorph JSON records with a manifest.
- `build_chemenv_reference.py`: Builds the legacy 102-compound coordination reference using ChemEnv.
- `build_coordination_reference.py`: Builds the legacy 102-compound coordination reference using CrystalNN, VoronoiNN, or EconNN.
- `build_icsd_coordination_reference.py`: Retrieves ICSD-positive ternary structures from MP and writes a resumable coordination-enriched CSV using ChemEnv and CrystalNN.
- `build_polymorph_reference.py`: Legacy combined MP retrieval-and-analysis workflow that also provides the shared coordination helper functions imported by `analyze_coordination.py`.
- `coordination_platform.py`: Calculates ChemEnv and CrystalNN coordination environments for the 102-compound reference without caching structures.
- `count_cached_atoms.py`: Counts cached raw structures by atomic-site range; it does not modify cache files.
- `download_structures.py`: Retrieves ICSD-positive ternary MP structures and caches one raw JSON file per material ID.
- `__init__.py`: Marks this directory as the `coordination_number_calculator` Python package.
- `README.md`: Documents setup, commands, outputs, and the purpose of each file in this directory.

All scripts use repository-relative defaults for files under `data/`; pass the relevant `--parquet`, `--cache-dir`, `--reference`, `--out`, or `--out-dir` option to override them. The older reference builders above require MP API access where they retrieve structures. Analysis reports, plots, and filter evaluation results are saved under `output_data/`.
