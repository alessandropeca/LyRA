#!/usr/bin/env python3
"""
Run NWAY matching on test catalogs for comparison with LyRA.

Runs NWAY once per catalog as primary (10 runs), then merges and
deduplicates results for a fair symmetric comparison.

Usage:
    python nway_test/run_nway.py
"""

import numpy as np
import pandas as pd
import nwaylib
import json
import time
import os
from pathlib import Path

# =============================================================================
# CONFIGURATION
# =============================================================================

INPUT_DIR = "test_catalogs"
OUTPUT_DIR = "nway_test"
N_CATALOGS = 10
SEARCH_RADIUS = 45.0       # arcsec (3 * max position error of 15")
PRIOR_COMPLETENESS = 0.3   # fraction expected to have counterparts
SKY_AREA = np.pi * 0.5**2  # ~0.785 sq deg (matches generate_test_catalogs.py)


def load_catalog(cat_id):
    """Load a single test catalog."""
    path = Path(INPUT_DIR) / f"catalog_{cat_id:02d}.parquet"
    return pd.read_parquet(path)


def build_match_table(cat_id, df):
    """Build an NWAY match_table dict from a catalog DataFrame."""
    return {
        'name': f'CAT{cat_id:02d}',
        'ra': df['ra'].values.copy(),
        'dec': df['dec'].values.copy(),
        'error': df['pos_error'].values.copy(),
        'area': SKY_AREA,
        'mags': [],
        'magnames': [],
        'maghists': [],
    }


def run_nway_single_primary(catalogs, match_tables, primary_id):
    """Run NWAY with one catalog as primary. Returns result DataFrame."""
    # Reorder: primary first, then rest in order
    order = [primary_id] + [i for i in range(N_CATALOGS) if i != primary_id]
    tables_ordered = [match_tables[i] for i in order]

    try:
        result = nwaylib.nway_match(
            tables_ordered,
            SEARCH_RADIUS,
            PRIOR_COMPLETENESS,
            min_prob=0.0,
            consider_unrelated_associations=True,
            store_mag_hists=False,
            logger=nwaylib.NullOutputLogger()
        )
    except nwaylib.EmptyResultException:
        print(f"    No matches found with primary={primary_id}")
        return None

    # Filter to actual matches (ncat > 1 and match_flag >= 1)
    result = result[(result['ncat'] > 1) & (result['match_flag'] >= 1)].copy()

    if len(result) == 0:
        return None

    # Extract source IDs mapping back to original catalog indices
    matches = []
    for _, row in result.iterrows():
        source_ids = {}
        catalog_ids = []
        for orig_cat_id in range(N_CATALOGS):
            col_name = f'CAT{orig_cat_id:02d}'
            idx = int(row[col_name])
            if idx >= 0:
                source_ids[orig_cat_id] = idx
                catalog_ids.append(orig_cat_id)

        matches.append({
            'catalog_ids': json.dumps(sorted(catalog_ids)),
            'source_ids': json.dumps(source_ids),
            'n_catalogs': len(catalog_ids),
            'prob_has_match': row['prob_has_match'],
            'prob_this_match': row['prob_this_match'],
            'match_flag': int(row['match_flag']),
            'dist_bayesfactor': row['dist_bayesfactor'],
            'max_separation': row['Separation_max'],
            'primary_catalog_id': primary_id,
        })

    return pd.DataFrame(matches)


def deduplicate_matches(all_matches_df):
    """Deduplicate matches from multiple primary runs.

    When the same set of sources appears in matches from different primary runs,
    keep the one with the highest prob_this_match.
    """
    # Create a canonical key from sorted catalog_ids + source_ids
    def make_key(row):
        src = json.loads(row['source_ids'])
        return tuple(sorted(src.items()))

    all_matches_df['_key'] = all_matches_df.apply(make_key, axis=1)

    # Keep best match per unique source combination
    deduped = all_matches_df.sort_values('prob_this_match', ascending=False)
    deduped = deduped.drop_duplicates(subset='_key', keep='first')
    deduped = deduped.drop(columns=['_key']).reset_index(drop=True)
    deduped.insert(0, 'match_id', range(len(deduped)))

    return deduped


def main():
    print("=" * 60)
    print("NWAY Matching on Test Catalogs")
    print("=" * 60)

    # Load all catalogs
    print(f"\nLoading {N_CATALOGS} catalogs from {INPUT_DIR}/...")
    catalogs = {}
    match_tables = {}
    for i in range(N_CATALOGS):
        df = load_catalog(i)
        catalogs[i] = df
        match_tables[i] = build_match_table(i, df)
        print(f"  Catalog {i:2d}: {len(df):5d} sources")

    # Run NWAY with each catalog as primary
    print(f"\nRunning NWAY (search_radius={SEARCH_RADIUS}\", "
          f"prior_completeness={PRIOR_COMPLETENESS})...")
    print("-" * 60)

    all_results = []
    t_start = time.time()

    for primary_id in range(N_CATALOGS):
        t0 = time.time()
        result = run_nway_single_primary(catalogs, match_tables, primary_id)
        dt = time.time() - t0

        if result is not None:
            all_results.append(result)
            print(f"  Primary={primary_id}: {len(result):5d} matches ({dt:.1f}s)")
        else:
            print(f"  Primary={primary_id}:     0 matches ({dt:.1f}s)")

    t_total = time.time() - t_start

    if not all_results:
        print("\nNo matches found by NWAY!")
        return

    # Merge and deduplicate
    all_matches = pd.concat(all_results, ignore_index=True)
    print(f"\n  Total matches before dedup: {len(all_matches)}")

    deduped = deduplicate_matches(all_matches)
    print(f"  Total matches after dedup:  {len(deduped)}")

    # Save results
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    output_path = Path(OUTPUT_DIR) / "nway_matches.parquet"
    deduped.to_parquet(output_path, index=False)

    timing_path = Path(OUTPUT_DIR) / "nway_timing.txt"
    with open(timing_path, 'w') as f:
        f.write(f"NWAY total time: {t_total:.2f} seconds\n")
        f.write(f"Search radius: {SEARCH_RADIUS} arcsec\n")
        f.write(f"Prior completeness: {PRIOR_COMPLETENESS}\n")
        f.write(f"N catalogs: {N_CATALOGS}\n")
        f.write(f"N primary runs: {N_CATALOGS}\n")
        f.write(f"Total matches (before dedup): {len(all_matches)}\n")
        f.write(f"Total matches (after dedup): {len(deduped)}\n")

    # Print summary
    print(f"\n{'=' * 60}")
    print(f"NWAY Results Summary")
    print(f"{'=' * 60}")
    print(f"  Total time:    {t_total:.2f}s")
    print(f"  Total matches: {len(deduped)}")

    # N-way distribution
    nway_dist = deduped['n_catalogs'].value_counts().sort_index()
    print(f"\n  N-way distribution:")
    for n, count in nway_dist.items():
        print(f"    {n}-way: {count}")

    # Probability distribution
    probs = deduped['prob_this_match']
    print(f"\n  Probability statistics:")
    print(f"    p > 0.9:  {(probs > 0.9).sum()}")
    print(f"    p > 0.5:  {(probs > 0.5).sum()}")
    print(f"    p > 0.1:  {(probs > 0.1).sum()}")
    print(f"    p > 0.01: {(probs > 0.01).sum()}")

    print(f"\n  Output saved to {output_path}")
    print("=" * 60)


if __name__ == "__main__":
    main()
