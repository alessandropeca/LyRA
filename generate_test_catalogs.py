#!/usr/bin/env python3
"""
Generate Test Catalogs for LyRA v2.1

Creates synthetic astronomical catalogs for testing the matching pipeline.
Catalogs have varying densities, position errors, and overlapping magnitude columns.

Usage:
    python generate_test_catalogs.py

Output:
    test_catalogs/catalog_00.parquet through catalog_09.parquet
    test_catalogs/test_config.yaml (ready-to-use config file)
"""

import numpy as np
import pandas as pd
import os
from pathlib import Path

# =============================================================================
# CONFIGURABLE PARAMETERS - Modify these as needed
# =============================================================================

# Number of catalogs to generate
N_CATALOGS = 10

# Sky area (degrees) - catalogs will overlap within this region
RA_CENTER = 180.0       # Center RA (degrees)
DEC_CENTER = 0.0        # Center Dec (degrees)
SKY_RADIUS = 0.5        # Radius in degrees (1 deg diameter area)

# Source counts per catalog (different densities)
# These are approximate - actual counts may vary slightly
SOURCE_COUNTS = [
    100,    # Catalog 0: Sparse (e.g., X-ray)
    500,    # Catalog 1: Medium-sparse
    1000,   # Catalog 2: Medium
    2000,   # Catalog 3: Medium-dense
    5000,   # Catalog 4: Dense (e.g., optical)
    3000,   # Catalog 5: Medium-dense
    1500,   # Catalog 6: Medium
    800,    # Catalog 7: Medium-sparse
    4000,   # Catalog 8: Dense
    2500,   # Catalog 9: Medium-dense
]

# Position errors per catalog (arcseconds)
# Range from X-ray-like (large) to optical-like (small)
POSITION_ERRORS = [
    15.0,   # Catalog 0: X-ray-like
    8.0,    # Catalog 1: Radio-like
    2.0,    # Catalog 2: IR-like
    0.5,    # Catalog 3: Optical-like
    0.1,    # Catalog 4: High-precision optical
    1.0,    # Catalog 5: Near-IR
    3.0,    # Catalog 6: Mid-IR
    5.0,    # Catalog 7: Far-IR
    0.3,    # Catalog 8: Optical
    0.8,    # Catalog 9: Near-IR
]

# Magnitude columns per catalog
# Format: [(col_name, has_error), ...]
# Some column names repeat across catalogs (e.g., mag_B, mag_R)
MAGNITUDE_COLUMNS = [
    # Catalog 0: X-ray flux columns
    [('flux_soft', True), ('flux_hard', True), ('flux_full', False), ('HR1', False), ('HR2', False)],
    # Catalog 1: Radio
    [('flux_1GHz', True), ('flux_5GHz', True), ('spectral_index', False), ('peak_flux', False), ('int_flux', False)],
    # Catalog 2: IR survey
    [('mag_J', True), ('mag_H', True), ('mag_K', False), ('mag_W1', False), ('mag_W2', False)],
    # Catalog 3: Optical (shares mag_B, mag_R with others)
    [('mag_B', True), ('mag_V', True), ('mag_R', False), ('mag_I', False), ('mag_U', False)],
    # Catalog 4: Deep optical (shares mag_B, mag_R)
    [('mag_g', True), ('mag_r', True), ('mag_B', False), ('mag_R', False), ('mag_i', False)],
    # Catalog 5: NIR (shares mag_J, mag_H, mag_K)
    [('mag_J', True), ('mag_H', True), ('mag_K', False), ('mag_Y', False), ('mag_Z', False)],
    # Catalog 6: MIR
    [('mag_W1', True), ('mag_W2', True), ('mag_W3', False), ('mag_W4', False), ('flux_24um', False)],
    # Catalog 7: FIR
    [('flux_70um', True), ('flux_160um', True), ('flux_250um', False), ('flux_350um', False), ('flux_500um', False)],
    # Catalog 8: Optical photometric (shares mag_B, mag_V, mag_R)
    [('mag_B', True), ('mag_V', True), ('mag_R', False), ('mag_I', False), ('mag_z', False)],
    # Catalog 9: Combined optical-NIR (shares multiple)
    [('mag_R', True), ('mag_I', True), ('mag_J', False), ('mag_H', False), ('mag_K', False)],
]

# Fraction of sources that are "real" (will appear in multiple catalogs)
# vs "noise" (appear in only one catalog)
REAL_SOURCE_FRACTION = 0.3

# Number of "true" underlying sources (will be detected across catalogs)
N_TRUE_SOURCES = 200

# Magnitude ranges
MAG_MIN = 12.0
MAG_MAX = 25.0
FLUX_MIN = 1e-6
FLUX_MAX = 1e-2

# Output directory
OUTPUT_DIR = "test_catalogs"

# Output format: 'parquet' or 'csv'
OUTPUT_FORMAT = 'parquet'

# Random seed for reproducibility
RANDOM_SEED = 42

# =============================================================================
# GENERATION FUNCTIONS
# =============================================================================

def generate_true_sources(n_sources, ra_center, dec_center, radius):
    """Generate the 'true' underlying source positions."""
    np.random.seed(RANDOM_SEED)

    # Uniform distribution in RA/Dec within circle
    r = radius * np.sqrt(np.random.uniform(0, 1, n_sources))
    theta = np.random.uniform(0, 2 * np.pi, n_sources)

    ra = ra_center + r * np.cos(theta) / np.cos(np.radians(dec_center))
    dec = dec_center + r * np.sin(theta)

    # Assign random "true" magnitudes
    true_mags = np.random.uniform(MAG_MIN, MAG_MAX, n_sources)

    return ra, dec, true_mags


def generate_catalog(cat_id, true_ra, true_dec, true_mags, n_sources, pos_error, mag_cols):
    """Generate a single catalog with mix of real detections and noise."""
    np.random.seed(RANDOM_SEED + cat_id * 1000)

    # Determine how many real vs noise sources
    n_real = int(n_sources * REAL_SOURCE_FRACTION)
    n_noise = n_sources - n_real

    # Select subset of true sources (detection probability varies)
    # Brighter sources more likely to be detected
    detection_prob = 1.0 - (true_mags - MAG_MIN) / (MAG_MAX - MAG_MIN) * 0.8
    detected_mask = np.random.random(len(true_mags)) < detection_prob
    detected_indices = np.where(detected_mask)[0]

    # Limit to n_real detections
    if len(detected_indices) > n_real:
        detected_indices = np.random.choice(detected_indices, n_real, replace=False)

    # Get detected true source positions with positional scatter
    real_ra = true_ra[detected_indices] + np.random.normal(0, pos_error/3600, len(detected_indices))
    real_dec = true_dec[detected_indices] + np.random.normal(0, pos_error/3600, len(detected_indices))
    real_mags_base = true_mags[detected_indices]

    # Generate noise sources (random positions)
    r = SKY_RADIUS * np.sqrt(np.random.uniform(0, 1, n_noise))
    theta = np.random.uniform(0, 2 * np.pi, n_noise)
    noise_ra = RA_CENTER + r * np.cos(theta) / np.cos(np.radians(DEC_CENTER))
    noise_dec = DEC_CENTER + r * np.sin(theta)
    noise_mags_base = np.random.uniform(MAG_MIN + 2, MAG_MAX, n_noise)  # Noise tends fainter

    # Combine real and noise
    all_ra = np.concatenate([real_ra, noise_ra])
    all_dec = np.concatenate([real_dec, noise_dec])
    all_mags_base = np.concatenate([real_mags_base, noise_mags_base])

    # Ground truth mapping: real detections -> true source index, noise -> -1
    true_source_ids = np.concatenate([
        detected_indices,
        np.full(n_noise, -1, dtype=int)
    ])

    # Shuffle
    shuffle_idx = np.random.permutation(len(all_ra))
    all_ra = all_ra[shuffle_idx]
    all_dec = all_dec[shuffle_idx]
    all_mags_base = all_mags_base[shuffle_idx]
    true_source_ids = true_source_ids[shuffle_idx]

    # Build DataFrame
    n_final = len(all_ra)
    data = {
        'source_id': np.arange(n_final),
        'ra': all_ra,
        'dec': all_dec,
        'pos_error': np.full(n_final, pos_error),
    }

    # Add magnitude columns
    for col_name, has_error in mag_cols:
        if 'flux' in col_name.lower():
            # Flux column: convert from magnitude
            flux = FLUX_MAX * 10**(-0.4 * (all_mags_base - MAG_MIN))
            flux += np.random.normal(0, flux * 0.1, n_final)  # 10% scatter
            flux = np.clip(flux, FLUX_MIN, FLUX_MAX)
            data[col_name] = flux

            if has_error:
                data[f'{col_name}_err'] = flux * np.random.uniform(0.05, 0.2, n_final)
        else:
            # Magnitude column
            mag_offset = np.random.uniform(-1, 1)  # Different zero-points
            mag_scatter = np.random.normal(0, 0.1, n_final)
            mags = all_mags_base + mag_offset + mag_scatter
            mags = np.clip(mags, MAG_MIN, MAG_MAX)
            data[col_name] = mags

            if has_error:
                # Fainter sources have larger errors
                base_err = 0.01 + 0.1 * (mags - MAG_MIN) / (MAG_MAX - MAG_MIN)
                data[f'{col_name}_err'] = base_err * np.random.uniform(0.8, 1.2, n_final)

    return pd.DataFrame(data), true_source_ids


def generate_config_file(output_dir, n_catalogs):
    """Generate a ready-to-use config.yaml for LyRA."""
    config = f"""# LyRA Test Configuration
# Generated by generate_test_catalogs.py

# Input catalogs
catalog_files:
"""
    for i in range(n_catalogs):
        config += f"  - {output_dir}/catalog_{i:02d}.{OUTPUT_FORMAT}\n"

    config += f"""
# Position errors per catalog (arcseconds)
position_errors:
"""
    for i in range(n_catalogs):
        config += f"  - pos_error  # Catalog {i}: use column\n"

    config += f"""
# Coordinate columns
ra_columns: [{', '.join(['ra'] * n_catalogs)}]
dec_columns: [{', '.join(['dec'] * n_catalogs)}]

# Angular resolutions (same as position errors for testing)
angular_resolutions: {POSITION_ERRORS[:n_catalogs]}

# Magnitude columns for B_phot calculation
magnitude_columns:
"""
    for i, mag_cols in enumerate(MAGNITUDE_COLUMNS[:n_catalogs]):
        col_names = [col[0] for col in mag_cols]
        config += f"  - [{', '.join(col_names)}]  # Catalog {i}\n"

    config += f"""
# Output columns (all magnitude columns)
output_columns:
"""
    for i, mag_cols in enumerate(MAGNITUDE_COLUMNS[:n_catalogs]):
        col_names = [col[0] for col in mag_cols]
        config += f"  - [{', '.join(col_names)}]\n"

    config += f"""
# Error columns for weighted averaging
output_column_errors:
"""
    for i, mag_cols in enumerate(MAGNITUDE_COLUMNS[:n_catalogs]):
        err_cols = [f"{col[0]}_err" for col in mag_cols if col[1]]
        config += f"  - [{', '.join(err_cols)}]\n"

    config += f"""
# Fallback weighting scheme when errors unavailable
averaging_fallback: "equal"

# ========== MATCHING THRESHOLDS ==========

posterior_probability_threshold: !!float 1e-50
min_bayes_factor_threshold: !!float 1e-30

# ========== MATCHING PARAMETERS ==========

search_radius_multiplier: 3.0
spatial_group_extent_multiplier: 2.5
random_pair_separation_multiplier: 2.5

# ========== PROCESSING PARAMETERS ==========

n_cpus: 4
healpix_nside: 512

# Output settings
output_dir: results_test/
save_diagnostics: true
save_plots: true
export_csv: true

# ========== HYPOTHESIS GENERATION ==========

hypothesis_exhaustive_threshold: 20
hypothesis_quality_percentile: 50
knn_k: 10
separation_matrix_threshold: 500
max_hypotheses_per_group: 100000

# ========== SMART CATALOG SELECTION (100+ CATALOGS) ==========

smart_catalog_selection_threshold: 6
max_n_way_match: 10
knn_k_hypothesis_min: 4
knn_k_hypothesis_max: 6
adaptive_k_sigma_threshold: 2.0
min_B_pos_improvement: 1.1

# Reproducibility
random_seed: 42
"""

    return config


def main():
    """Generate all test catalogs."""
    print("=" * 60)
    print("LyRA Test Catalog Generator")
    print("=" * 60)

    # Create output directory
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # Generate true underlying sources
    print(f"\nGenerating {N_TRUE_SOURCES} true underlying sources...")
    true_ra, true_dec, true_mags = generate_true_sources(
        N_TRUE_SOURCES, RA_CENTER, DEC_CENTER, SKY_RADIUS
    )

    # Save ground truth: true source positions and magnitudes
    gt_sources = pd.DataFrame({
        'true_source_id': np.arange(N_TRUE_SOURCES),
        'ra_true': true_ra,
        'dec_true': true_dec,
        'mag_true': true_mags,
    })
    gt_sources.to_parquet(Path(OUTPUT_DIR) / 'ground_truth_sources.parquet', index=False)
    print(f"  Saved ground_truth_sources.parquet ({N_TRUE_SOURCES} true sources)")

    # Generate each catalog
    print(f"\nGenerating {N_CATALOGS} catalogs:")
    print("-" * 60)

    all_gt_detections = []
    for i in range(N_CATALOGS):
        n_sources = SOURCE_COUNTS[i]
        pos_error = POSITION_ERRORS[i]
        mag_cols = MAGNITUDE_COLUMNS[i]

        df, true_source_ids = generate_catalog(i, true_ra, true_dec, true_mags, n_sources, pos_error, mag_cols)

        # Save catalog
        output_path = Path(OUTPUT_DIR) / f"catalog_{i:02d}.{OUTPUT_FORMAT}"
        if OUTPUT_FORMAT == 'parquet':
            df.to_parquet(output_path, index=False)
        else:
            df.to_csv(output_path, index=False)

        # Collect ground truth detection mapping
        gt_det = pd.DataFrame({
            'catalog_id': i,
            'source_id': np.arange(len(df)),
            'true_source_id': true_source_ids,
            'is_real': true_source_ids >= 0,
        })
        all_gt_detections.append(gt_det)

        # Print summary
        n_real = (true_source_ids >= 0).sum()
        mag_col_names = [col[0] for col in mag_cols]
        print(f"  Catalog {i:2d}: {len(df):5d} sources ({n_real:3d} real), "
              f"pos_err={pos_error:5.1f}\", "
              f"mags: {', '.join(mag_col_names[:3])}...")

    # Save combined ground truth detections
    gt_detections = pd.concat(all_gt_detections, ignore_index=True)
    gt_detections.to_parquet(Path(OUTPUT_DIR) / 'ground_truth_detections.parquet', index=False)
    print(f"\n  Saved ground_truth_detections.parquet ({len(gt_detections)} detections)")

    # Generate config file
    config_content = generate_config_file(OUTPUT_DIR, N_CATALOGS)
    config_path = Path(OUTPUT_DIR) / "test_config.yaml"
    with open(config_path, 'w') as f:
        f.write(config_content)

    print("-" * 60)
    print(f"\nOutput files saved to: {OUTPUT_DIR}/")
    print(f"  - {N_CATALOGS} catalog files (catalog_00.{OUTPUT_FORMAT} ... catalog_{N_CATALOGS-1:02d}.{OUTPUT_FORMAT})")
    print(f"  - test_config.yaml (ready-to-use config)")

    # Summary statistics
    total_sources = sum(SOURCE_COUNTS[:N_CATALOGS])
    print(f"\nSummary:")
    print(f"  - Total sources: {total_sources:,}")
    print(f"  - True sources: {N_TRUE_SOURCES}")
    print(f"  - Sky area: {np.pi * SKY_RADIUS**2:.4f} deg^2")
    print(f"  - Position errors: {min(POSITION_ERRORS[:N_CATALOGS]):.1f}\" - {max(POSITION_ERRORS[:N_CATALOGS]):.1f}\"")

    print(f"\nTo run LyRA with test catalogs:")
    print(f"  python lyra_main.py {OUTPUT_DIR}/test_config.yaml")
    print("=" * 60)


if __name__ == "__main__":
    main()
