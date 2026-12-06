#!/usr/bin/env python3
"""analyze_mp_scale_results.py - Generate analysis report for Materials Project scale evaluation.

This script reads the mp_eval_per_row.csv output from run_mp_scale.py and generates
a comprehensive markdown analysis report similar to the experimental results analysis.

Usage:
    python analysis_scripts/analyze_mp_scale_results.py --csv output_data/mp_scale_results/mp_eval_per_row.csv --out output_data/mp_scale_results/mp_scale_analysis.md
    python analysis_scripts/analyze_mp_scale_results.py --csv output_data/mp_scale_results/mp_eval_per_row.csv --ehull 0.001
"""
from __future__ import annotations
import argparse
import csv
from datetime import datetime
from pathlib import Path
from collections import defaultdict


def load_mp_results(csv_path: str):
    """Load MP evaluation results from CSV."""
    results = []
    with open(csv_path, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            # Parse boolean/numeric values
            results.append({
                'composition': row['composition'],
                'chem_class': row['chem_class'],
                'icsd_positive': bool(int(row['icsd_positive'])),
                'energy_above_hull': float(row['energy_above_hull']),
                'ox_A': row['ox_A'],
                'ox_B': row['ox_B'],
                'ox_X': row['ox_X'],
                'pass_R1': None if row['pass_R1'] == '' else bool(int(row['pass_R1'])),
                'pass_R2': None if row['pass_R2'] == '' else bool(int(row['pass_R2'])),
                'pass_R3': None if row['pass_R3'] == '' else bool(int(row['pass_R3'])),
                'pass_R1R2R3': None if row['pass_R1R2R3'] == '' else bool(int(row['pass_R1R2R3'])),
            })
    return results


def calculate_metrics(data, filter_key, base_rate):
    """Calculate precision, recall, F1, and enrichment factor for a filter."""
    # Only consider compounds where the filter was evaluated (not None)
    evaluated = [d for d in data if d[filter_key] is not None]
    if not evaluated:
        return {
            'evaluated': 0,
            'retained': 0,
            'true_positives': 0,
            'precision': 0.0,
            'recall': 0.0,
            'f1': 0.0,
            'enrichment': 0.0
        }
    
    # Calculate metrics
    retained = [d for d in evaluated if d[filter_key]]
    true_positives = [d for d in retained if d['icsd_positive']]
    total_positives = [d for d in evaluated if d['icsd_positive']]
    
    n_eval = len(evaluated)
    n_ret = len(retained)
    n_tp = len(true_positives)
    n_pos = len(total_positives)
    
    precision = n_tp / n_ret if n_ret > 0 else 0.0
    recall = n_tp / n_pos if n_pos > 0 else 0.0
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) > 0 else 0.0
    enrichment = precision / base_rate if base_rate > 0 else 0.0
    
    return {
        'evaluated': n_eval,
        'retained': n_ret,
        'true_positives': n_tp,
        'total_positives': n_pos,
        'precision': precision,
        'recall': recall,
        'f1': f1,
        'enrichment': enrichment
    }


def generate_report(data, csv_path, ehull_threshold=None, output_path=None):
    """Generate markdown analysis report."""
    
    # Apply energy hull filter if specified
    if ehull_threshold is not None:
        data_filtered = [d for d in data if d['energy_above_hull'] <= ehull_threshold]
        ehull_note = f" (E_hull ≤ {ehull_threshold} eV/atom)"
    else:
        data_filtered = data
        ehull_note = ""
    
    # Calculate base rate (ICSD positive rate)
    n_total = len(data_filtered)
    n_icsd = sum(1 for d in data_filtered if d['icsd_positive'])
    base_rate = n_icsd / n_total if n_total > 0 else 0.0
    
    # Calculate baseline (no filter)
    baseline = {
        'evaluated': n_total,
        'retained': n_total,
        'true_positives': n_icsd,
        'precision': base_rate,
        'recall': 1.0,
        'f1': 2 * base_rate / (base_rate + 1.0),
        'enrichment': 1.0
    }
    
    # Calculate metrics for each filter
    r1_metrics = calculate_metrics(data_filtered, 'pass_R1', base_rate)
    r2_metrics = calculate_metrics(data_filtered, 'pass_R2', base_rate)
    r3_metrics = calculate_metrics(data_filtered, 'pass_R3', base_rate)
    r123_metrics = calculate_metrics(data_filtered, 'pass_R1R2R3', base_rate)
    
    # Calculate per-class metrics
    classes = sorted(set(d['chem_class'] for d in data_filtered))
    class_metrics = {}
    for cls in classes:
        class_data = [d for d in data_filtered if d['chem_class'] == cls]
        n_cls_total = len(class_data)
        n_cls_icsd = sum(1 for d in class_data if d['icsd_positive'])
        cls_base_rate = n_cls_icsd / n_cls_total if n_cls_total > 0 else 0.0
        
        class_metrics[cls] = {
            'base_rate': cls_base_rate,
            'total': n_cls_total,
            'icsd_positive': n_cls_icsd,
            'R1': calculate_metrics(class_data, 'pass_R1', cls_base_rate),
            'R2': calculate_metrics(class_data, 'pass_R2', cls_base_rate),
            'R3': calculate_metrics(class_data, 'pass_R3', cls_base_rate),
            'R1R2R3': calculate_metrics(class_data, 'pass_R1R2R3', cls_base_rate),
        }
    
    # Generate markdown report
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    
    report = f"""# Materials Project Scale Analysis{ehull_note}

**Generated:** {timestamp}

**Data source:** {Path(csv_path).name}

**Total compounds:** {n_total:,}
**ICSD positive:** {n_icsd:,} ({100*base_rate:.2f}%)

## Executive Summary

This analysis evaluates synthesis prediction filters (R1, R2, R3) on {n_total:,} ternary compounds from the Materials Project database{ehull_note}.

**Key findings:**
- Base ICSD-positive rate: {100*base_rate:.2f}%
- Best individual filter: {'R2 (ionic radii)' if r2_metrics['enrichment'] >= r3_metrics['enrichment'] else 'R3 (electronegativity)'} (EF={max(r2_metrics['enrichment'], r3_metrics['enrichment']):.2f})
- Combined filter R1∩R2∩R3: EF={r123_metrics['enrichment']:.2f}, Precision={r123_metrics['precision']:.3f}

## Overall Filter Performance

### Individual Filters

| Filter | Evaluated | Retained | ICSD+ | Precision | Recall | F1 | Enrichment |
|--------|-----------|----------|-------|-----------|--------|----|------------|
| Baseline | {baseline['evaluated']:,} | {baseline['retained']:,} | {baseline['true_positives']:,} | {baseline['precision']:.3f} | {baseline['recall']:.3f} | {baseline['f1']:.3f} | {baseline['enrichment']:.2f} |
| R1 (Stoichiometry) | {r1_metrics['evaluated']:,} | {r1_metrics['retained']:,} | {r1_metrics['true_positives']:,} | {r1_metrics['precision']:.3f} | {r1_metrics['recall']:.3f} | {r1_metrics['f1']:.3f} | {r1_metrics['enrichment']:.2f} |
| R2 (Ionic radii) | {r2_metrics['evaluated']:,} | {r2_metrics['retained']:,} | {r2_metrics['true_positives']:,} | {r2_metrics['precision']:.3f} | {r2_metrics['recall']:.3f} | {r2_metrics['f1']:.3f} | {r2_metrics['enrichment']:.2f} |
| R3 (Electronegativity) | {r3_metrics['evaluated']:,} | {r3_metrics['retained']:,} | {r3_metrics['true_positives']:,} | {r3_metrics['precision']:.3f} | {r3_metrics['recall']:.3f} | {r3_metrics['f1']:.3f} | {r3_metrics['enrichment']:.2f} |

### Combined Filter

| Filter | Evaluated | Retained | ICSD+ | Precision | Recall | F1 | Enrichment |
|--------|-----------|----------|-------|-----------|--------|----|------------|
| R1∩R2∩R3 | {r123_metrics['evaluated']:,} | {r123_metrics['retained']:,} | {r123_metrics['true_positives']:,} | {r123_metrics['precision']:.3f} | {r123_metrics['recall']:.3f} | {r123_metrics['f1']:.3f} | {r123_metrics['enrichment']:.2f} |

## Per-Chemistry-Class Analysis

"""
    
    for cls in classes:
        cm = class_metrics[cls]
        report += f"""### {cls.replace('_', ' ').title()}

**Total compounds:** {cm['total']:,} | **ICSD positive:** {cm['icsd_positive']:,} ({100*cm['base_rate']:.2f}%)

| Filter | Evaluated | Retained | ICSD+ | Precision | Enrichment |
|--------|-----------|----------|-------|-----------|------------|
| R1 | {cm['R1']['evaluated']:,} | {cm['R1']['retained']:,} | {cm['R1']['true_positives']:,} | {cm['R1']['precision']:.3f} | {cm['R1']['enrichment']:.2f} |
| R2 | {cm['R2']['evaluated']:,} | {cm['R2']['retained']:,} | {cm['R2']['true_positives']:,} | {cm['R2']['precision']:.3f} | {cm['R2']['enrichment']:.2f} |
| R3 | {cm['R3']['evaluated']:,} | {cm['R3']['retained']:,} | {cm['R3']['true_positives']:,} | {cm['R3']['precision']:.3f} | {cm['R3']['enrichment']:.2f} |
| R1∩R2∩R3 | {cm['R1R2R3']['evaluated']:,} | {cm['R1R2R3']['retained']:,} | {cm['R1R2R3']['true_positives']:,} | {cm['R1R2R3']['precision']:.3f} | {cm['R1R2R3']['enrichment']:.2f} |

"""
    
    # Coverage statistics
    n_with_ox = sum(1 for d in data_filtered if d['ox_A'] != '')
    n_r2_eval = sum(1 for d in data_filtered if d['pass_R2'] is not None)
    n_r3_eval = sum(1 for d in data_filtered if d['pass_R3'] is not None)
    
    report += f"""## Coverage and Oxidation State Statistics

- Compounds with oxidation states: {n_with_ox:,} ({100*n_with_ox/n_total:.1f}%)
- Compounds evaluated by R2: {n_r2_eval:,} ({100*n_r2_eval/n_total:.1f}%)
- Compounds evaluated by R3: {n_r3_eval:,} ({100*n_r3_eval/n_total:.1f}%)

**Note:** R2 and R3 require oxidation state assignments, so their coverage is limited to compounds 
where pymatgen's oxi_state_guesses() succeeded.

## Key Insights

1. **Enrichment over baseline:** The combined R1∩R2∩R3 filter achieves {r123_metrics['enrichment']:.2f}× enrichment 
   over the baseline ICSD-positive rate of {100*base_rate:.2f}%.

2. **Filter coverage:** R1 (stoichiometry) evaluates all compounds, while R2 and R3 are limited to 
   ~{100*n_r2_eval/n_total:.0f}% with successful oxidation state assignments.

3. **Precision vs. Recall tradeoff:** R1∩R2∩R3 retains {r123_metrics['retained']:,} compounds 
   ({100*r123_metrics['retained']/r123_metrics['evaluated']:.1f}% of evaluated) with {100*r123_metrics['precision']:.1f}% precision.

4. **Chemistry class variation:** Enrichment factors vary significantly by chemistry class, 
   reflecting different structural constraints and data availability.

---

**Analysis generated:** {timestamp}
**Script:** analyze_mp_scale_results.py
"""
    
    if output_path:
        with open(output_path, 'w', encoding='utf-8') as f:
            f.write(report)
        print(f"Report written to: {output_path}")
    else:
        print(report)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--csv', required=True, help='Input CSV file (mp_eval_per_row.csv)')
    parser.add_argument('--out', help='Output markdown file (default: print to stdout)')
    parser.add_argument('--ehull', type=float, default=None,
                        help='Filter to compounds with energy_above_hull <= threshold (eV/atom)')
    args = parser.parse_args()
    
    print(f"Loading data from {args.csv}...")
    data = load_mp_results(args.csv)
    print(f"Loaded {len(data):,} compounds")
    
    if args.ehull is not None:
        n_filtered = sum(1 for d in data if d['energy_above_hull'] <= args.ehull)
        print(f"Filtering to E_hull <= {args.ehull}: {n_filtered:,} compounds")
    
    print("\nGenerating analysis report...")
    generate_report(data, args.csv, args.ehull, args.out)
    print("Done!")


if __name__ == '__main__':
    main()
