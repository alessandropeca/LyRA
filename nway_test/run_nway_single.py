#!/usr/bin/env python3
"""
Run NWAY matching with a single primary catalog (worst resolution).

Uses Catalog 0 (15" position error, 100 sources) as the sole primary,
matching against all 9 other catalogs in a single NWAY run. This is
closer to NWAY's intended use case (e.g., X-ray catalog as primary).

Usage:
    python nway_test/run_nway_single.py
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
PRIMARY_ID = 0              # Catalog 0: worst resolution (15" pos error)
SEARCH_RADIUS = 45.0        # arcsec (3 * max position error of 15")
PRIOR_COMPLETENESS = 0.3    # fraction expected to have counterparts
SKY_AREA = np.pi * 0.5**2   # ~0.785 sq deg (matches generate_test_catalogs.py)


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


def main():
    print("=" * 60)
    print("NWAY Single-Primary Matching (Catalog 0 = primary)")
    print("=" * 60)

    # Load all catalogs
    print(f"\nLoading {N_CATALOGS} catalogs from {INPUT_DIR}/...")
    catalogs = {}
    match_tables = {}
    for i in range(N_CATALOGS):
        df = load_catalog(i)
        catalogs[i] = df
        match_tables[i] = build_match_table(i, df)
        marker = " <-- PRIMARY" if i == PRIMARY_ID else ""
        print(f"  Catalog {i:2d}: {len(df):5d} sources, "
              f"pos_err={df['pos_error'].iloc[0]:.1f}\"{marker}")

    # Order: primary first, then rest
    order = [PRIMARY_ID] + [i for i in range(N_CATALOGS) if i != PRIMARY_ID]
    tables_ordered = [match_tables[i] for i in order]

    # Run NWAY
    print(f"\nRunning NWAY (search_radius={SEARCH_RADIUS}\", "
          f"prior_completeness={PRIOR_COMPLETENESS})...")
    print(f"  Primary: Catalog {PRIMARY_ID} ({len(catalogs[PRIMARY_ID])} sources, "
          f"{catalogs[PRIMARY_ID]['pos_error'].iloc[0]:.1f}\" error)")
    print("-" * 60)

    t_start = time.time()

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
        print("No matches found by NWAY!")
        return

    t_total = time.time() - t_start

    print(f"  Raw results: {len(result)} rows ({t_total:.1f}s)")

    # Filter to actual matches (ncat > 1 and match_flag >= 1)
    result = result[(result['ncat'] > 1) & (result['match_flag'] >= 1)].copy()
    print(f"  After filtering (ncat>1, match_flag>=1): {len(result)} matches")

    if len(result) == 0:
        print("\nNo matches after filtering!")
        return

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
            'primary_catalog_id': PRIMARY_ID,
        })

    matches_df = pd.DataFrame(matches)
    matches_df.insert(0, 'match_id', range(len(matches_df)))

    # Save results
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    output_path = Path(OUTPUT_DIR) / "nway_single_primary_matches.parquet"
    matches_df.to_parquet(output_path, index=False)

    timing_path = Path(OUTPUT_DIR) / "nway_single_primary_timing.txt"
    with open(timing_path, 'w') as f:
        f.write(f"NWAY single-primary total time: {t_total:.2f} seconds\n")
        f.write(f"Primary catalog: {PRIMARY_ID}\n")
        f.write(f"Search radius: {SEARCH_RADIUS} arcsec\n")
        f.write(f"Prior completeness: {PRIOR_COMPLETENESS}\n")
        f.write(f"N catalogs: {N_CATALOGS}\n")
        f.write(f"Total matches: {len(matches_df)}\n")

    # Print summary
    print(f"\n{'=' * 60}")
    print(f"NWAY Single-Primary Results Summary")
    print(f"{'=' * 60}")
    print(f"  Total time:    {t_total:.2f}s")
    print(f"  Total matches: {len(matches_df)}")

    # N-way distribution
    nway_dist = matches_df['n_catalogs'].value_counts().sort_index()
    print(f"\n  N-way distribution:")
    for n, count in nway_dist.items():
        print(f"    {n}-way: {count}")

    # Probability distribution
    probs = matches_df['prob_this_match']
    print(f"\n  Probability statistics:")
    print(f"    p > 0.9:  {(probs > 0.9).sum()}")
    print(f"    p > 0.5:  {(probs > 0.5).sum()}")
    print(f"    p > 0.1:  {(probs > 0.1).sum()}")
    print(f"    p > 0.01: {(probs > 0.01).sum()}")

    print(f"\n  Output saved to {output_path}")
    print("=" * 60)


if __name__ == "__main__":
    main()
