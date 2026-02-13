#!/usr/bin/env python3
"""
Compare LyRA v2.1 vs NWAY (single-primary) vs NWAY (10-primary) against ground truth.

Evaluates NWAY run with Catalog 0 as sole primary (worst resolution, 15" error)
alongside the full 10-primary NWAY run and LyRA results.

Usage:
    python nway_test/compare_single_primary.py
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
NWAY_10PRIMARY_PATH = "nway_test/nway_matches.parquet"
NWAY_SINGLE_PATH = "nway_test/nway_single_primary_matches.parquet"
NWAY_SINGLE_TIMING_PATH = "nway_test/nway_single_primary_timing.txt"
NWAY_10PRIMARY_TIMING_PATH = "nway_test/nway_timing.txt"
LYRA_LOG_PATH = "results_test/execution_log.txt"
REPORT_PATH = "nway_test/single_primary_report.md"

THRESHOLDS = [0.0, 0.01, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95]


# =============================================================================
# GROUND TRUTH (reused from compare_lyra_nway.py)
# =============================================================================

def load_ground_truth():
    """Load ground truth and build lookup tables."""
    gt_sources = pd.read_parquet(GT_SOURCES_PATH)
    gt_detections = pd.read_parquet(GT_DETECTIONS_PATH)

    gt_lookup = {}
    for _, row in gt_detections.iterrows():
        gt_lookup[(int(row['catalog_id']), int(row['source_id']))] = int(row['true_source_id'])

    return gt_sources, gt_detections, gt_lookup


def compute_expected_matches(gt_detections):
    """Compute the ideal matching answer from ground truth."""
    real = gt_detections[gt_detections['is_real']].copy()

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
        })

    return matches


def load_nway_results(path):
    """Load NWAY matches from a parquet file."""
    nway = pd.read_parquet(path)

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


def read_timing(path):
    """Read timing from a timing file."""
    try:
        with open(path, 'r') as f:
            for line in f:
                if "total time" in line.lower() or "time" in line.lower():
                    parts = line.strip().split(":")
                    if len(parts) >= 2:
                        return parts[-1].strip()
    except FileNotFoundError:
        pass
    return "N/A"


# =============================================================================
# EVALUATION (reused from compare_lyra_nway.py)
# =============================================================================

def classify_match(pairs, gt_lookup):
    """Classify a single match against ground truth."""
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


def compute_metrics(matches, gt_lookup, expected_matches, n_matchable, threshold):
    """Compute completeness, purity, and F1 at a given probability threshold."""
    accepted = [m for m in matches if m['probability'] >= threshold]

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

def generate_report(gt_sources, gt_detections, expected_matches, n_matchable, gt_lookup,
                    lyra_matches, nway_single_matches, nway_10primary_matches,
                    lyra_metrics, nway_single_metrics, nway_10primary_metrics,
                    nway_single_time, nway_10primary_time):
    """Generate markdown comparison report."""

    lines = []
    lines.append("# LyRA v2.1 vs NWAY (Single-Primary) vs NWAY (10-Primary) - Comparison Report")
    lines.append("")

    # Dataset summary
    lines.append("## 1. Dataset Summary")
    lines.append("")
    lines.append(f"- **True sources**: {len(gt_sources)}")
    lines.append(f"- **Catalogs**: 10")
    lines.append(f"- **Total detections**: {len(gt_detections)}")
    lines.append(f"- **Real detections**: {gt_detections['is_real'].sum()}")
    lines.append(f"- **Noise detections**: {(~gt_detections['is_real']).sum()}")
    lines.append("")

    pos_errors = [15.0, 8.0, 2.0, 0.5, 0.1, 1.0, 3.0, 5.0, 0.3, 0.8]
    lines.append("### Per-Catalog Breakdown")
    lines.append("")
    lines.append("| Catalog | Total | Real | Noise | Pos Error (\") |")
    lines.append("|---------|-------|------|-------|---------------|")
    for cat_id in range(10):
        cat_data = gt_detections[gt_detections['catalog_id'] == cat_id]
        n_total = len(cat_data)
        n_real = cat_data['is_real'].sum()
        n_noise = n_total - n_real
        marker = " **(primary)**" if cat_id == 0 else ""
        lines.append(f"| {cat_id}{marker} | {n_total} | {n_real} | {n_noise} | {pos_errors[cat_id]} |")
    lines.append("")

    # Ground truth baseline
    lines.append("## 2. Ground Truth Baseline")
    lines.append("")
    lines.append(f"- **True sources detectable in 2+ catalogs**: {n_matchable}")
    lines.append("")

    nway_expected = Counter()
    for cats in expected_matches.values():
        nway_expected[len(cats)] += 1
    lines.append("### Expected N-way Distribution")
    lines.append("")
    lines.append("| N-way | Count |")
    lines.append("|-------|-------|")
    for n in sorted(nway_expected.keys()):
        lines.append(f"| {n} | {nway_expected[n]} |")
    lines.append("")

    # Test description
    lines.append("## 3. Test Description")
    lines.append("")
    lines.append("This test compares three approaches:")
    lines.append("")
    lines.append("| Method | Description |")
    lines.append("|--------|-------------|")
    lines.append("| **LyRA v2.1** | Symmetric Bayesian matching (all catalogs equal) |")
    lines.append("| **NWAY (single-primary)** | Catalog 0 as sole primary (15\" error, 100 sources) |")
    lines.append("| **NWAY (10-primary)** | 10 runs merged (one per catalog as primary) |")
    lines.append("")
    lines.append("The single-primary test reflects NWAY's intended use case: choosing the ")
    lines.append("worst-resolution catalog (e.g., X-ray) as primary and matching against ")
    lines.append("higher-resolution catalogs. The 10-primary test gives NWAY the best ")
    lines.append("possible chance by trying every catalog as primary.")
    lines.append("")

    # Results summaries
    lines.append("## 4. Results Summary")
    lines.append("")
    lines.append("| Metric | LyRA | NWAY (single) | NWAY (10-primary) |")
    lines.append("|--------|------|---------------|-------------------|")
    lines.append(f"| Total matches | {len(lyra_matches)} | {len(nway_single_matches)} | {len(nway_10primary_matches)} |")
    lines.append(f"| Timing | - | {nway_single_time} | {nway_10primary_time} |")
    lines.append("")

    # N-way distribution comparison
    lyra_nway = Counter(m['n_catalogs'] for m in lyra_matches)
    single_nway = Counter(m['n_catalogs'] for m in nway_single_matches)
    ten_nway = Counter(m['n_catalogs'] for m in nway_10primary_matches)
    all_ns = sorted(set(list(lyra_nway.keys()) + list(single_nway.keys()) + list(ten_nway.keys())))

    lines.append("### N-way Distribution (all matches, no threshold)")
    lines.append("")
    lines.append("| N-way | Expected | LyRA | NWAY (single) | NWAY (10-primary) |")
    lines.append("|-------|----------|------|---------------|-------------------|")
    for n in all_ns:
        if n < 2:
            continue
        lines.append(f"| {n} | {nway_expected.get(n, 0)} | {lyra_nway.get(n, 0)} | "
                     f"{single_nway.get(n, 0)} | {ten_nway.get(n, 0)} |")
    lines.append("")

    # Head-to-head metrics
    lines.append("## 5. Head-to-Head Comparison")
    lines.append("")
    lines.append("### Metrics at Key Thresholds")
    lines.append("")
    lines.append("| Threshold | Method | Accepted | Correct | Contam. | False | Completeness | Purity | F1 |")
    lines.append("|-----------|--------|----------|---------|---------|-------|--------------|--------|----|")

    for t in THRESHOLDS:
        lm = next((m for m in lyra_metrics if m['threshold'] == t), None)
        sm = next((m for m in nway_single_metrics if m['threshold'] == t), None)
        tm = next((m for m in nway_10primary_metrics if m['threshold'] == t), None)
        if lm:
            lines.append(f"| {t:.2f} | LyRA | {lm['n_accepted']} | {lm['n_correct']} | "
                         f"{lm['n_contaminated']} | {lm['n_false']} | "
                         f"{lm['completeness']:.3f} | {lm['purity']:.3f} | {lm['f1']:.3f} |")
        if sm:
            lines.append(f"| {t:.2f} | NWAY-1 | {sm['n_accepted']} | {sm['n_correct']} | "
                         f"{sm['n_contaminated']} | {sm['n_false']} | "
                         f"{sm['completeness']:.3f} | {sm['purity']:.3f} | {sm['f1']:.3f} |")
        if tm:
            lines.append(f"| {t:.2f} | NWAY-10 | {tm['n_accepted']} | {tm['n_correct']} | "
                         f"{tm['n_contaminated']} | {tm['n_false']} | "
                         f"{tm['completeness']:.3f} | {tm['purity']:.3f} | {tm['f1']:.3f} |")
    lines.append("")

    # Failure mode analysis at threshold 0.1
    lines.append("## 6. Failure Mode Analysis (threshold >= 0.1)")
    lines.append("")

    lyra_correct = set()
    single_correct = set()
    ten_correct = set()

    for m in lyra_matches:
        cls, tsid = classify_match(m['pairs'], gt_lookup)
        if cls == 'correct' and m['probability'] >= 0.1:
            lyra_correct.add(tsid)
    for m in nway_single_matches:
        cls, tsid = classify_match(m['pairs'], gt_lookup)
        if cls == 'correct' and m['probability'] >= 0.1:
            single_correct.add(tsid)
    for m in nway_10primary_matches:
        cls, tsid = classify_match(m['pairs'], gt_lookup)
        if cls == 'correct' and m['probability'] >= 0.1:
            ten_correct.add(tsid)

    all_recovered = lyra_correct | single_correct | ten_correct

    lines.append("### Overlap of Correctly Recovered True Sources")
    lines.append("")
    lines.append(f"- **All three correct**: {len(lyra_correct & single_correct & ten_correct)}")
    lines.append(f"- **LyRA only**: {len(lyra_correct - single_correct - ten_correct)}")
    lines.append(f"- **NWAY-single only**: {len(single_correct - lyra_correct - ten_correct)}")
    lines.append(f"- **NWAY-10 only**: {len(ten_correct - lyra_correct - single_correct)}")
    lines.append(f"- **LyRA + NWAY-single (not NWAY-10)**: {len((lyra_correct & single_correct) - ten_correct)}")
    lines.append(f"- **LyRA + NWAY-10 (not NWAY-single)**: {len((lyra_correct & ten_correct) - single_correct)}")
    lines.append(f"- **NWAY-single + NWAY-10 (not LyRA)**: {len((single_correct & ten_correct) - lyra_correct)}")
    lines.append(f"- **Neither**: {n_matchable - len(all_recovered)}")
    lines.append("")

    # Impact of single vs 10-primary
    lines.append("### Single-Primary vs 10-Primary Impact")
    lines.append("")
    lost = ten_correct - single_correct
    gained = single_correct - ten_correct
    lines.append(f"- Sources found by NWAY-10 but **lost** by NWAY-single: {len(lost)}")
    lines.append(f"- Sources found by NWAY-single but **not** by NWAY-10: {len(gained)}")
    lines.append("")
    if lost:
        lines.append("This shows the cost of using a single primary catalog: matches that ")
        lines.append("don't involve the primary catalog's sources cannot be found.")
    lines.append("")

    # Key takeaways
    lines.append("## 7. Key Takeaways")
    lines.append("")
    lines.append("1. **NWAY single-primary is limited to matches involving the primary catalog** - ")
    lines.append("   associations between non-primary catalogs are missed entirely.")
    lines.append("2. **LyRA's symmetric approach** treats all catalogs equally, finding matches ")
    lines.append("   regardless of which catalogs are involved.")
    lines.append("3. **NWAY's 10-primary workaround** partially addresses this but requires ")
    lines.append("   N separate runs and deduplication.")
    lines.append("")

    return "\n".join(lines)


# =============================================================================
# MAIN
# =============================================================================

def main():
    print("=" * 60)
    print("LyRA v2.1 vs NWAY (Single-Primary) vs NWAY (10-Primary)")
    print("=" * 60)

    # Load ground truth
    print("\nLoading ground truth...")
    gt_sources, gt_detections, gt_lookup = load_ground_truth()
    expected_matches, n_matchable = compute_expected_matches(gt_detections)
    print(f"  True sources: {len(gt_sources)}")
    print(f"  Matchable (in 2+ catalogs): {n_matchable}")

    # Load results
    print("\nLoading LyRA results...")
    lyra_matches = load_lyra_results()
    print(f"  LyRA matches: {len(lyra_matches)}")

    print("\nLoading NWAY single-primary results...")
    nway_single_matches = load_nway_results(NWAY_SINGLE_PATH)
    print(f"  NWAY single-primary matches: {len(nway_single_matches)}")

    print("\nLoading NWAY 10-primary results...")
    nway_10primary_matches = load_nway_results(NWAY_10PRIMARY_PATH)
    print(f"  NWAY 10-primary matches: {len(nway_10primary_matches)}")

    # Read timings
    nway_single_time = read_timing(NWAY_SINGLE_TIMING_PATH)
    nway_10primary_time = read_timing(NWAY_10PRIMARY_TIMING_PATH)

    # Compute metrics at all thresholds
    print("\nComputing metrics...")
    lyra_metrics = []
    nway_single_metrics = []
    nway_10primary_metrics = []
    for t in THRESHOLDS:
        lyra_metrics.append(compute_metrics(lyra_matches, gt_lookup, expected_matches, n_matchable, t))
        nway_single_metrics.append(compute_metrics(nway_single_matches, gt_lookup, expected_matches, n_matchable, t))
        nway_10primary_metrics.append(compute_metrics(nway_10primary_matches, gt_lookup, expected_matches, n_matchable, t))

    # Print quick summary
    print("\n" + "-" * 60)
    print("Quick Summary (threshold >= 0.1):")
    lm = next(m for m in lyra_metrics if m['threshold'] == 0.1)
    sm = next(m for m in nway_single_metrics if m['threshold'] == 0.1)
    tm = next(m for m in nway_10primary_metrics if m['threshold'] == 0.1)
    print(f"                   LyRA   NWAY-1  NWAY-10")
    print(f"  Accepted:      {lm['n_accepted']:5d}   {sm['n_accepted']:5d}    {tm['n_accepted']:5d}")
    print(f"  Correct:       {lm['n_correct']:5d}   {sm['n_correct']:5d}    {tm['n_correct']:5d}")
    print(f"  Completeness:  {lm['completeness']:.3f}   {sm['completeness']:.3f}    {tm['completeness']:.3f}")
    print(f"  Purity:        {lm['purity']:.3f}   {sm['purity']:.3f}    {tm['purity']:.3f}")
    print(f"  F1:            {lm['f1']:.3f}   {sm['f1']:.3f}    {tm['f1']:.3f}")

    # Generate report
    print("\nGenerating comparison report...")
    report = generate_report(
        gt_sources, gt_detections, expected_matches, n_matchable, gt_lookup,
        lyra_matches, nway_single_matches, nway_10primary_matches,
        lyra_metrics, nway_single_metrics, nway_10primary_metrics,
        nway_single_time, nway_10primary_time,
    )

    with open(REPORT_PATH, 'w') as f:
        f.write(report)

    print(f"  Report saved to {REPORT_PATH}")
    print("=" * 60)


if __name__ == "__main__":
    main()
