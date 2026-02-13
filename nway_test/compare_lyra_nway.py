#!/usr/bin/env python3
"""
Compare LyRA v2.1 vs NWAY matching results against ground truth.

Loads ground truth, LyRA results, and NWAY results, evaluates each
match for correctness, computes metrics, and generates a comparison report.

Usage:
    python nway_test/compare_lyra_nway.py
"""

import numpy as np
import pandas as pd
import json
from pathlib import Path
from collections import Counter

# =============================================================================
# PATHS
# =============================================================================

GT_SOURCES_PATH = "test_catalogs/ground_truth_sources.parquet"
GT_DETECTIONS_PATH = "test_catalogs/ground_truth_detections.parquet"
LYRA_HYPOTHESES_PATH = "results_test/all_hypotheses.parquet"
LYRA_CATALOG_PATH = "results_test/lyra_catalog.parquet"
LYRA_LOG_PATH = "results_test/execution_log.txt"
NWAY_MATCHES_PATH = "nway_test/nway_matches.parquet"
NWAY_TIMING_PATH = "nway_test/nway_timing.txt"
REPORT_PATH = "nway_test/comparison_report.md"

THRESHOLDS = [0.0, 0.01, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95]


# =============================================================================
# GROUND TRUTH
# =============================================================================

def load_ground_truth():
    """Load ground truth and build lookup tables."""
    gt_sources = pd.read_parquet(GT_SOURCES_PATH)
    gt_detections = pd.read_parquet(GT_DETECTIONS_PATH)

    # Build lookup: (catalog_id, source_id) -> true_source_id
    gt_lookup = {}
    for _, row in gt_detections.iterrows():
        gt_lookup[(int(row['catalog_id']), int(row['source_id']))] = int(row['true_source_id'])

    return gt_sources, gt_detections, gt_lookup


def compute_expected_matches(gt_detections):
    """Compute the ideal matching answer from ground truth.

    Returns:
        expected: dict mapping true_source_id -> set of catalog_ids it appears in
        n_matchable: number of true sources detectable in 2+ catalogs
    """
    real = gt_detections[gt_detections['is_real']].copy()

    # For each true source, find which catalogs detected it
    expected = {}
    for _, row in real.iterrows():
        tsid = int(row['true_source_id'])
        if tsid not in expected:
            expected[tsid] = set()
        expected[tsid].add(int(row['catalog_id']))

    n_matchable = sum(1 for cats in expected.values() if len(cats) >= 2)
    return expected, n_matchable


# =============================================================================
# LOAD RESULTS
# =============================================================================

def load_lyra_results():
    """Load LyRA matches with per-source (catalog_id, source_id) pairs."""
    hyp = pd.read_parquet(LYRA_HYPOTHESES_PATH)
    lyra = hyp[(hyp['globally_selected'] == True) & (hyp['n_catalogs'] > 1)].copy()

    matches = []
    for _, row in lyra.iterrows():
        sources = row['sources']
        pairs = []
        for src in sources:
            pairs.append((int(src['catalog_id']), int(src['source_id'])))
        matches.append({
            'pairs': pairs,
            'n_catalogs': int(row['n_catalogs']),
            'probability': float(row['posterior_probability']),
            'bayes_factor': float(row['B_total']),
        })

    return matches


def load_nway_results():
    """Load NWAY matches with per-source (catalog_id, source_id) pairs."""
    nway = pd.read_parquet(NWAY_MATCHES_PATH)

    matches = []
    for _, row in nway.iterrows():
        source_ids = json.loads(row['source_ids'])
        pairs = [(int(cat_id), int(src_id)) for cat_id, src_id in source_ids.items()]
        matches.append({
            'pairs': pairs,
            'n_catalogs': int(row['n_catalogs']),
            'probability': float(row['prob_this_match']),
        })

    return matches


# =============================================================================
# EVALUATION
# =============================================================================

def classify_match(pairs, gt_lookup):
    """Classify a single match against ground truth.

    Returns:
        'correct':       All sources share the same true_source_id (none is noise)
        'contaminated':  Mix of real + noise, or multiple true sources
        'false':         All noise, or all from different true sources
        true_source_id:  The true source ID if correct, else -1
    """
    true_ids = set()
    has_noise = False
    for cat_id, src_id in pairs:
        tsid = gt_lookup.get((cat_id, src_id), -1)
        if tsid == -1:
            has_noise = True
        else:
            true_ids.add(tsid)

    if len(true_ids) == 1 and not has_noise:
        return 'correct', true_ids.pop()
    elif len(true_ids) == 1 and has_noise:
        return 'contaminated', true_ids.pop()
    elif len(true_ids) > 1:
        return 'contaminated', -1
    else:
        return 'false', -1


def compute_metrics(matches, gt_lookup, expected_matches, n_matchable, threshold, prob_key='probability'):
    """Compute completeness, purity, and F1 at a given probability threshold."""
    accepted = [m for m in matches if m[prob_key] >= threshold]

    # Set of true sources that are actually matchable (in 2+ catalogs)
    matchable_tsids = {tsid for tsid, cats in expected_matches.items() if len(cats) >= 2}

    if not accepted:
        return {
            'threshold': threshold,
            'n_accepted': 0,
            'n_correct': 0,
            'n_contaminated': 0,
            'n_false': 0,
            'completeness': 0.0,
            'purity': 0.0,
            'f1': 0.0,
            'nway_dist': Counter(),
        }

    n_correct = 0
    n_contaminated = 0
    n_false = 0
    recovered_true_sources = set()
    nway_dist = Counter()

    for m in accepted:
        classification, tsid = classify_match(m['pairs'], gt_lookup)
        nway_dist[m['n_catalogs']] += 1

        if classification == 'correct':
            n_correct += 1
            if tsid in matchable_tsids:
                recovered_true_sources.add(tsid)
        elif classification == 'contaminated':
            n_contaminated += 1
            if tsid >= 0 and tsid in matchable_tsids:
                recovered_true_sources.add(tsid)
        else:
            n_false += 1

    n_accepted = len(accepted)
    completeness = len(recovered_true_sources) / n_matchable if n_matchable > 0 else 0
    purity = n_correct / n_accepted if n_accepted > 0 else 0
    f1 = 2 * completeness * purity / (completeness + purity) if (completeness + purity) > 0 else 0

    return {
        'threshold': threshold,
        'n_accepted': n_accepted,
        'n_correct': n_correct,
        'n_contaminated': n_contaminated,
        'n_false': n_false,
        'completeness': completeness,
        'purity': purity,
        'f1': f1,
        'nway_dist': nway_dist,
    }


# =============================================================================
# REPORT GENERATION
# =============================================================================

def generate_report(gt_sources, gt_detections, expected_matches, n_matchable,
                    lyra_matches, nway_matches, lyra_metrics, nway_metrics):
    """Generate markdown comparison report."""

    lines = []
    lines.append("# LyRA v2.1 vs NWAY - Comparison Report")
    lines.append("")
    lines.append("## 1. Dataset Summary")
    lines.append("")
    lines.append(f"- **True sources**: {len(gt_sources)}")
    lines.append(f"- **Catalogs**: 10")
    lines.append(f"- **Total detections**: {len(gt_detections)}")
    lines.append(f"- **Real detections**: {gt_detections['is_real'].sum()}")
    lines.append(f"- **Noise detections**: {(~gt_detections['is_real']).sum()}")
    lines.append("")

    # Per-catalog breakdown
    lines.append("### Per-Catalog Breakdown")
    lines.append("")
    lines.append("| Catalog | Total | Real | Noise | Pos Error (\") |")
    lines.append("|---------|-------|------|-------|---------------|")
    pos_errors = [15.0, 8.0, 2.0, 0.5, 0.1, 1.0, 3.0, 5.0, 0.3, 0.8]
    for cat_id in range(10):
        cat_data = gt_detections[gt_detections['catalog_id'] == cat_id]
        n_total = len(cat_data)
        n_real = cat_data['is_real'].sum()
        n_noise = n_total - n_real
        lines.append(f"| {cat_id} | {n_total} | {n_real} | {n_noise} | {pos_errors[cat_id]} |")
    lines.append("")

    # Expected matches
    lines.append("## 2. Ground Truth Baseline")
    lines.append("")
    lines.append(f"- **True sources detectable in 2+ catalogs**: {n_matchable}")
    lines.append("")

    nway_expected = Counter()
    for cats in expected_matches.values():
        nway_expected[len(cats)] += 1
    lines.append("### Expected N-way Distribution (from ground truth)")
    lines.append("")
    lines.append("| N-way | Count |")
    lines.append("|-------|-------|")
    for n in sorted(nway_expected.keys()):
        lines.append(f"| {n} | {nway_expected[n]} |")
    lines.append("")

    # LyRA timing
    lyra_time = "N/A"
    try:
        with open(LYRA_LOG_PATH, 'r') as f:
            lyra_time_content = f.read()
    except FileNotFoundError:
        lyra_time_content = ""

    # NWAY timing
    nway_time = "N/A"
    try:
        with open(NWAY_TIMING_PATH, 'r') as f:
            for line in f:
                if "total time" in line.lower():
                    nway_time = line.strip().split(":")[1].strip()
    except FileNotFoundError:
        pass

    # LyRA results
    lines.append("## 3. LyRA Results Summary")
    lines.append("")
    lines.append(f"- **Total matches**: {len(lyra_matches)}")
    lyra_nway = Counter(m['n_catalogs'] for m in lyra_matches)
    for n in sorted(lyra_nway.keys()):
        lines.append(f"  - {n}-way: {lyra_nway[n]}")
    lines.append("")

    # NWAY results
    lines.append("## 4. NWAY Results Summary")
    lines.append("")
    lines.append(f"- **Total matches**: {len(nway_matches)}")
    lines.append(f"- **Total time**: {nway_time}")
    nway_nway = Counter(m['n_catalogs'] for m in nway_matches)
    for n in sorted(nway_nway.keys()):
        lines.append(f"  - {n}-way: {nway_nway[n]}")
    lines.append("")

    # Head-to-head comparison
    lines.append("## 5. Head-to-Head Comparison")
    lines.append("")
    lines.append("### Metrics at Key Thresholds")
    lines.append("")
    lines.append("| Threshold | Method | Accepted | Correct | Contaminated | False | Completeness | Purity | F1 |")
    lines.append("|-----------|--------|----------|---------|--------------|-------|--------------|--------|----|")

    for t in THRESHOLDS:
        lm = next((m for m in lyra_metrics if m['threshold'] == t), None)
        nm = next((m for m in nway_metrics if m['threshold'] == t), None)
        if lm:
            lines.append(f"| {t:.2f} | LyRA | {lm['n_accepted']} | {lm['n_correct']} | "
                         f"{lm['n_contaminated']} | {lm['n_false']} | "
                         f"{lm['completeness']:.3f} | {lm['purity']:.3f} | {lm['f1']:.3f} |")
        if nm:
            lines.append(f"| {t:.2f} | NWAY | {nm['n_accepted']} | {nm['n_correct']} | "
                         f"{nm['n_contaminated']} | {nm['n_false']} | "
                         f"{nm['completeness']:.3f} | {nm['purity']:.3f} | {nm['f1']:.3f} |")
    lines.append("")

    # N-way distribution comparison at threshold 0.1
    lines.append("### N-way Match Distribution (threshold >= 0.1)")
    lines.append("")
    lm_01 = next((m for m in lyra_metrics if m['threshold'] == 0.1), None)
    nm_01 = next((m for m in nway_metrics if m['threshold'] == 0.1), None)

    if lm_01 and nm_01:
        all_nways = sorted(set(list(lm_01['nway_dist'].keys()) + list(nm_01['nway_dist'].keys()) + list(nway_expected.keys())))
        lines.append("| N-way | Expected | LyRA | NWAY |")
        lines.append("|-------|----------|------|------|")
        for n in all_nways:
            if n < 2:
                continue
            lines.append(f"| {n} | {nway_expected.get(n, 0)} | "
                         f"{lm_01['nway_dist'].get(n, 0)} | {nm_01['nway_dist'].get(n, 0)} |")
        lines.append("")

    # Architectural differences
    lines.append("## 6. Key Architectural Differences")
    lines.append("")
    lines.append("| Feature | LyRA v2.1 | NWAY |")
    lines.append("|---------|-----------|------|")
    lines.append("| Matching approach | Symmetric (all catalogs equal) | Primary-catalog-based |")
    lines.append("| Hypothesis generation | Spatial groups + exhaustive/KNN | Cross-product within search radius |")
    lines.append("| Position likelihood | Pineau et al. 2017 (chi-squared) | Bayesian distance (log Bayes factor) |")
    lines.append("| Prior | Symmetric density prior | Completeness-based prior |")
    lines.append("| N-way matching | Native N-way (any combination) | Primary must be present |")
    lines.append("| Spatial indexing | HEALPix + connected components | HEALPix cross-product |")
    lines.append("")
    lines.append("**Note**: To make NWAY symmetric, we ran it 10 times (once per catalog as primary) and merged results. "
                 "Standard NWAY usage picks one primary catalog.")
    lines.append("")

    # Failure mode analysis
    lines.append("## 7. Failure Mode Analysis")
    lines.append("")

    # Analyze LyRA-only and NWAY-only correct matches
    lyra_correct_tsids = set()
    nway_correct_tsids = set()
    for m in lyra_matches:
        cls, tsid = classify_match(m['pairs'], gt_lookup_global)
        if cls == 'correct' and m['probability'] >= 0.1:
            lyra_correct_tsids.add(tsid)
    for m in nway_matches:
        cls, tsid = classify_match(m['pairs'], gt_lookup_global)
        if cls == 'correct' and m['probability'] >= 0.1:
            nway_correct_tsids.add(tsid)

    lyra_only = lyra_correct_tsids - nway_correct_tsids
    nway_only = nway_correct_tsids - lyra_correct_tsids
    both = lyra_correct_tsids & nway_correct_tsids

    lines.append(f"At threshold >= 0.1:")
    lines.append(f"- **Both correct**: {len(both)} true sources")
    lines.append(f"- **LyRA only**: {len(lyra_only)} true sources")
    lines.append(f"- **NWAY only**: {len(nway_only)} true sources")
    lines.append(f"- **Neither**: {n_matchable - len(lyra_correct_tsids | nway_correct_tsids)} true sources")
    lines.append("")

    return "\n".join(lines)


# =============================================================================
# MAIN
# =============================================================================

# Global for use in report generation
gt_lookup_global = {}

def main():
    global gt_lookup_global

    print("=" * 60)
    print("LyRA v2.1 vs NWAY - Comparison")
    print("=" * 60)

    # Load ground truth
    print("\nLoading ground truth...")
    gt_sources, gt_detections, gt_lookup = load_ground_truth()
    gt_lookup_global = gt_lookup
    expected_matches, n_matchable = compute_expected_matches(gt_detections)
    print(f"  True sources: {len(gt_sources)}")
    print(f"  Matchable (in 2+ catalogs): {n_matchable}")

    # Load results
    print("\nLoading LyRA results...")
    lyra_matches = load_lyra_results()
    print(f"  LyRA matches: {len(lyra_matches)}")

    print("\nLoading NWAY results...")
    nway_matches = load_nway_results()
    print(f"  NWAY matches: {len(nway_matches)}")

    # Compute metrics at all thresholds
    print("\nComputing metrics...")
    lyra_metrics = []
    nway_metrics = []
    for t in THRESHOLDS:
        lm = compute_metrics(lyra_matches, gt_lookup, expected_matches, n_matchable, t)
        nm = compute_metrics(nway_matches, gt_lookup, expected_matches, n_matchable, t)
        lyra_metrics.append(lm)
        nway_metrics.append(nm)

    # Print quick summary
    print("\n" + "-" * 60)
    print("Quick Summary (threshold >= 0.1):")
    lm = next(m for m in lyra_metrics if m['threshold'] == 0.1)
    nm = next(m for m in nway_metrics if m['threshold'] == 0.1)
    print(f"                   LyRA    NWAY")
    print(f"  Accepted:      {lm['n_accepted']:5d}   {nm['n_accepted']:5d}")
    print(f"  Correct:       {lm['n_correct']:5d}   {nm['n_correct']:5d}")
    print(f"  Completeness:  {lm['completeness']:.3f}   {nm['completeness']:.3f}")
    print(f"  Purity:        {lm['purity']:.3f}   {nm['purity']:.3f}")
    print(f"  F1:            {lm['f1']:.3f}   {nm['f1']:.3f}")

    # Generate report
    print("\nGenerating comparison report...")
    report = generate_report(gt_sources, gt_detections, expected_matches, n_matchable,
                             lyra_matches, nway_matches, lyra_metrics, nway_metrics)

    with open(REPORT_PATH, 'w') as f:
        f.write(report)

    print(f"  Report saved to {REPORT_PATH}")
    print("=" * 60)


if __name__ == "__main__":
    main()
