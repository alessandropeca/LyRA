#!/usr/bin/python
"""
LyRA v2.1 - Bayesian Multi-Catalog Astronomical Source Matching
==============================================================
Usage: python lyra_main.py config.yaml
"""

import faulthandler
faulthandler.enable()

import numpy as np
import pandas as pd
from astropy.coordinates import Longitude, Latitude
import astropy.units as u
from astropy_healpix import HEALPix
import yaml
import json
from functools import partial
import argparse
import sys
import os
import time
import warnings
from pathlib import Path
from multiprocessing import cpu_count
from itertools import combinations, product
import math
from math import factorial
from collections import defaultdict
from typing import List, Dict, Tuple, Optional, Callable
from tqdm import tqdm
from concurrent.futures import ProcessPoolExecutor, as_completed
import random
import traceback
import tempfile
import pickle
import select
import gc
import struct
import shutil
import mmap
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.special import gammaln
from scipy.stats import chi2 as _chi2_dist
import pyarrow as pa
import pyarrow.parquet as pq
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')
warnings.filterwarnings("ignore")

# Worker-process globals for shared read-only objects (set via initializer, avoids per-task pickling)
_bayesian_worker_config = None
_bayesian_worker_photometric_distributions = None
_bayesian_worker_pixel_densities = None
_bayesian_worker_pixel_coverage = None
# density_estimator 'split' (2026-11-29): (rho per source, flat; per-catalog offsets), index
# offsets[catalog_id] + source_id. Set by _init_bayesian_worker; None = per-pixel densities.
_local_density = None
LOG_4PI = np.log(4.0 * np.pi)  # full-sky solid angle; the odds contain no pixel area (2026-09-28)

# Pre-computed factorial lookup table (n=0..200) — avoids repeated factorial() calls in hot path
# Upper bound 200 covers any conceivable hypothesis size regardless of config values
_FACTORIAL_CACHE = [factorial(i) for i in range(201)]

# Encoding factor for packing (catalog_id, source_id) → int64 in IPC and binary
# accumulators. Caller assumes source_id < 10^9 per catalog. Used by the worker
# (process_single_spatial_group) to slim its return payload, and by the parent
# (run_budavari_comprehensive_matching) to write/decode encoded_ids.bin.
ENCODE_SHIFT = 10**9


def _mix64(x):
    """SplitMix64 finalizer — deterministic 64-bit avalanche hash of int64 values.

    Used to build a collision-resistant per-hypothesis signature for deterministic
    tie-breaking in the global greedy assignment (so equal-posterior hypotheses sort
    in a fixed, run-independent order rather than by parallel-worker arrival order).
    Operates element-wise on a numpy int64 array via uint64 wraparound arithmetic.
    """
    z = x.astype(np.uint64)
    z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    z = z ^ (z >> np.uint64(31))
    return z


# ================== UTILITY FUNCTIONS ==================
def angular_separation(ra1, dec1, ra2, dec2):
    """
    Vectorized angular separation using the Vincenty formula.

    Handles scalars and arrays. Returns separation in arcseconds.
    Mathematically identical to astropy SkyCoord.separation() but
    avoids SkyCoord object construction overhead (~60x faster for scalars).

    Reference: Vincenty (1975); same formula used internally by astropy.
    """
    ra1_rad = np.radians(np.asarray(ra1, dtype=np.float64))
    dec1_rad = np.radians(np.asarray(dec1, dtype=np.float64))
    ra2_rad = np.radians(np.asarray(ra2, dtype=np.float64))
    dec2_rad = np.radians(np.asarray(dec2, dtype=np.float64))

    dra = ra2_rad - ra1_rad
    cos_dec1 = np.cos(dec1_rad)
    cos_dec2 = np.cos(dec2_rad)
    sin_dec1 = np.sin(dec1_rad)
    sin_dec2 = np.sin(dec2_rad)
    sin_dra = np.sin(dra)
    cos_dra = np.cos(dra)

    num1 = cos_dec2 * sin_dra
    num2 = cos_dec1 * sin_dec2 - sin_dec1 * cos_dec2 * cos_dra
    denominator = sin_dec1 * sin_dec2 + cos_dec1 * cos_dec2 * cos_dra

    sep_rad = np.arctan2(np.sqrt(num1**2 + num2**2), denominator)

    result = np.degrees(sep_rad) * 3600.0
    return float(result) if np.ndim(result) == 0 else result


def angular_to_chord_distance(radius_arcsec):
    """Convert angular radius to chord distance on unit sphere"""
    radius_rad = np.radians(radius_arcsec / 3600.0)
    return 2.0 * np.sin(radius_rad / 2.0)

def union_find_components(pairs, n_points):
    """Find connected components using sparse matrix CSR"""
    if len(pairs) == 0:
        return [[i] for i in range(n_points)]

    # Create sparse adjacency matrix
    row = np.concatenate([pairs[:, 0], pairs[:, 1]])
    col = np.concatenate([pairs[:, 1], pairs[:, 0]])
    data = np.ones(len(row))

    adj_matrix = csr_matrix((data, (row, col)), shape=(n_points, n_points))

    # Find connected components
    n_components, labels = connected_components(adj_matrix, directed=False)

    # Group indices by component label
    components = []
    for i in range(n_components):
        component_indices = np.where(labels == i)[0].tolist()
        if len(component_indices) > 0:
            components.append(component_indices)

    return components

def build_cartesian_coords(sources: List[Dict]) -> np.ndarray:
    """Convert RA/Dec to 3D Cartesian unit vectors for spatial indexing - VECTORIZED"""
    n = len(sources)

    # Extract coordinates as arrays (vectorized)
    ras = np.array([s['ra'] for s in sources])
    decs = np.array([s['dec'] for s in sources])

    if not np.all(np.isfinite(ras)) or not np.all(np.isfinite(decs)):
        bad_indices = np.where(~(np.isfinite(ras) & np.isfinite(decs)))[0]
        raise ValueError(f"Invalid coordinates at indices: {bad_indices}")

    # Vectorized trigonometry
    ra_rad, dec_rad = np.radians(ras), np.radians(decs)
    coords = np.zeros((n, 3), dtype=np.float64)
    coords[:, 0] = np.cos(dec_rad) * np.cos(ra_rad)
    coords[:, 1] = np.cos(dec_rad) * np.sin(ra_rad)
    coords[:, 2] = np.sin(dec_rad)

    return coords


# ================== CATALOG I/O FUNCTIONS ================== 
def read_catalog(file_path: str) -> pd.DataFrame:
    """Read catalog with automatic format detection"""
    path = Path(file_path)
    
    if not path.exists():
        raise FileNotFoundError(f"Catalog not found: {file_path}")
    
    if path.suffix.lower() == '.parquet':
        return pd.read_parquet(file_path)
    elif path.suffix.lower() == '.csv':
        return pd.read_csv(file_path)
    else:
        return pd.read_csv(file_path)



# ================== CONFIGURATION MANAGEMENT ================== 
def load_and_validate_config(config_path: str) -> Dict:
    """Load and validate configuration from YAML file"""
    try:
        with open(config_path, 'r') as f:
            config = yaml.safe_load(f)

        # Set defaults
        config.setdefault('healpix_nside', 512)
        config.setdefault('search_radius_multiplier', 4.0)
        config.setdefault('min_bayes_factor_threshold', 1e-6)
        config.setdefault('n_cpus', cpu_count())
        config.setdefault('output_dir', 'results')
        config.setdefault('save_diagnostics', False)
        config.setdefault('save_plots', False)
        config.setdefault('spatial_group_extent_multiplier', 2.5)
        config.setdefault('random_pair_separation_multiplier', 2.5)
        # Local density estimator of the prior (2026-11-29): 'pixel' = n / pixel area (until
        # the 2026-11-13 release), 'split' = adaptive split-test cell (compute_split_local_densities)
        config.setdefault('density_estimator', 'pixel')
        config.setdefault('density_split_p', 0.0027)
        config.setdefault('density_cap_factor', 10.0)
        if config['density_estimator'] not in ('pixel', 'split'):
            raise ValueError(f"density_estimator must be 'pixel' or 'split', not {config['density_estimator']!r}")

        # Output column defaults (for 100+ catalog scalability)
        config.setdefault('output_columns', config.get('magnitude_columns', []))
        config.setdefault('averaging_fallback', 'equal')
        config.setdefault('export_csv', True)

        # Validate required keys, lengths, and numeric parameters
        required = ['catalog_files', 'position_errors', 'ra_columns', 'dec_columns', 'magnitude_columns', 'angular_resolutions']
        missing = [k for k in required if k not in config]
        if missing:
            raise ValueError(f"Missing keys: {', '.join(missing)}")

        n_cats = len(config['catalog_files'])
        for key in ['position_errors', 'ra_columns', 'dec_columns', 'magnitude_columns', 'angular_resolutions']:
            if len(config[key]) != n_cats:
                raise ValueError(f"{key} length {len(config[key])} != {n_cats} catalogs")

        for key in ['search_radius_multiplier', 'min_bayes_factor_threshold']:
            if key in config:
                config[key] = float(config[key])
                if config[key] <= 0:
                    raise ValueError(f"{key} must be positive")

        # Convert posterior_probability_threshold to float (YAML may parse 1e-50 as string).
        # This is the legacy single-knob fallback; three new semantic keys
        # (acceptance_threshold / unsure_threshold / photo_skip_threshold) default
        # to its value when absent. Backwards compatible — existing configs unchanged.
        if 'posterior_probability_threshold' in config:
            config['posterior_probability_threshold'] = float(config['posterior_probability_threshold'])

        # Three semantic threshold keys (replaces the single-knob design).
        # Each defaults to posterior_probability_threshold (if set) or 0.05 fallback.
        # Splitting matters because the three gates test different metrics:
        #   - acceptance_threshold:  filters match_probability (group-independent) at Phase 3
        #   - unsure_threshold:      RETIRED — the UNSURE flag is now structural (see Gate 2)
        #   - photo_skip_threshold:  filters posterior_pos_only (group-independent) for B_phot early-exit
        legacy_threshold = config.get('posterior_probability_threshold', 0.05)
        for new_key in ('acceptance_threshold', 'unsure_threshold', 'photo_skip_threshold'):
            if new_key in config:
                config[new_key] = float(config[new_key])
                if config[new_key] < 0:
                    raise ValueError(f"{new_key} must be non-negative")
            else:
                config[new_key] = float(legacy_threshold)

        # Astrometric coincidence reattach (post-greedy, optional).
        # When enabled, walks unmatched sources after greedy and attaches each
        # one whose closest cross-catalog neighbor in a winning hypothesis is
        # within the strict threshold (always) or relaxed threshold (with extra
        # σ-asymmetry guard). See docs in config.yaml.
        config['astrometric_coincidence_reattach'] = bool(
            config.get('astrometric_coincidence_reattach', False)
        )
        # Outer search bound (unchanged): pairs beyond this are never attached.
        if 'astrometric_coincidence_relaxed_threshold' in config:
            config['astrometric_coincidence_relaxed_threshold'] = float(
                config['astrometric_coincidence_relaxed_threshold']
            )
            if config['astrometric_coincidence_relaxed_threshold'] <= 0:
                raise ValueError("astrometric_coincidence_relaxed_threshold must be positive")
        else:
            config['astrometric_coincidence_relaxed_threshold'] = 0.1

        # Single Mahalanobis decision rule (added 2026-05-09 — replaces the
        # previous two-zone σ-asymmetry heuristic). Threshold is the d cutoff
        # in the 2-D Rayleigh credibility region: d = sep / √(σ_a² + σ_b²) < t
        # accepts. The framework's own chi² test applied post-hoc.
        # Default 1.5 = Rayleigh ~67% (≈1σ-equivalent coverage in 2-D).
        # Conservative choice; 2.0 (≈86.5%) and 2.45 (≈95%) also reasonable.
        if 'astrometric_coincidence_mahalanobis_threshold' in config:
            config['astrometric_coincidence_mahalanobis_threshold'] = float(
                config['astrometric_coincidence_mahalanobis_threshold']
            )
            if config['astrometric_coincidence_mahalanobis_threshold'] <= 0:
                raise ValueError("astrometric_coincidence_mahalanobis_threshold must be positive")
        else:
            config['astrometric_coincidence_mahalanobis_threshold'] = 1.5

        # Deprecated 2026-05-09: zone-split + σ-asymmetry heuristic replaced by
        # single Mahalanobis test. These knobs are now ignored. Warn once if set
        # so users notice and update their configs.
        for deprecated_key in ('astrometric_coincidence_strict_threshold',
                               'astrometric_coincidence_relaxed_sigma_asymmetry'):
            if deprecated_key in config:
                warnings.warn(
                    f"{deprecated_key} is deprecated as of 2026-05-09 and ignored. "
                    f"The reattach rule is now Mahalanobis-d < "
                    f"astrometric_coincidence_mahalanobis_threshold (default 1.5) "
                    f"across the full 0-{config['astrometric_coincidence_relaxed_threshold']}″ range.",
                    DeprecationWarning,
                    stacklevel=2,
                )

        # Consolidation pass (added 2026-05-08): consume small matches into
        # larger ones using the same Mahalanobis criterion as orphan attach.
        # k=0 disables.
        consolidate_k = config.get('astrometric_coincidence_consolidate_max_n_cats', 2)
        if not isinstance(consolidate_k, int) or consolidate_k < 0:
            raise ValueError(
                "astrometric_coincidence_consolidate_max_n_cats must be a non-negative int"
            )
        config['astrometric_coincidence_consolidate_max_n_cats'] = consolidate_k

        # Validate output_columns length
        if len(config['output_columns']) != n_cats:
            raise ValueError(f"output_columns length {len(config['output_columns'])} != {n_cats} catalogs")

        # Set default for output_column_errors (empty lists for each catalog)
        if 'output_column_errors' not in config:
            config['output_column_errors'] = [[] for _ in range(n_cats)]
        elif len(config['output_column_errors']) != n_cats:
            raise ValueError(f"output_column_errors length {len(config['output_column_errors'])} != {n_cats} catalogs")

        # Validate averaging_fallback
        valid_fallbacks = ['equal', 'position_error', 'catalog_weights']
        if config['averaging_fallback'] not in valid_fallbacks:
            raise ValueError(f"averaging_fallback must be one of {valid_fallbacks}")

        # Validate catalog_averaging_weights if using catalog_weights fallback
        if config['averaging_fallback'] == 'catalog_weights':
            if 'catalog_averaging_weights' not in config:
                raise ValueError("catalog_averaging_weights required when averaging_fallback='catalog_weights'")
            if len(config['catalog_averaging_weights']) != n_cats:
                raise ValueError(f"catalog_averaging_weights length != {n_cats} catalogs")
            for w in config['catalog_averaging_weights']:
                if not (0.0 <= w <= 1.0):
                    raise ValueError("catalog_averaging_weights must be between 0 and 1")

        # ═══════════════════════════════════════════════════════════════
        # SMART CATALOG SELECTION PARAMETERS (Section 25)
        # ═══════════════════════════════════════════════════════════════
        config.setdefault('smart_catalog_selection_threshold', 6)
        config.setdefault('max_n_way_match', 100)
        config.setdefault('candidates_per_catalog', 3)
        config.setdefault('hypothesis_swap_max_iterations', 5)
        config.setdefault('emit_intermediate_hypotheses', True)

        # Validate smart_catalog_selection_threshold
        smart_thresh = int(config.get('smart_catalog_selection_threshold', 6))
        config['smart_catalog_selection_threshold'] = smart_thresh
        if smart_thresh < 2 or smart_thresh > 50:
            raise ValueError(f"smart_catalog_selection_threshold must be 2-50, got {smart_thresh}")

        # Validate max_n_way_match
        # Upper bound 200 matches _FACTORIAL_CACHE size; supports 100+ real counterparts
        # found in dense AGNDB-style fields without silently truncating the hypothesis.
        max_n = int(config.get('max_n_way_match', 100))
        config['max_n_way_match'] = max_n
        if max_n < 2 or max_n > 200:
            raise ValueError(f"max_n_way_match must be 2-200, got {max_n}")

        # Validate candidates_per_catalog (top-k harvested per other catalog per anchor)
        cand_per_cat = int(config.get('candidates_per_catalog', 3))
        config['candidates_per_catalog'] = cand_per_cat
        if cand_per_cat < 1 or cand_per_cat > 20:
            raise ValueError(f"candidates_per_catalog must be 1-20, got {cand_per_cat}")

        # Validate hypothesis_swap_max_iterations (swap refinement cap)
        swap_iters = int(config.get('hypothesis_swap_max_iterations', 5))
        config['hypothesis_swap_max_iterations'] = swap_iters
        if swap_iters < 0 or swap_iters > 50:
            raise ValueError(f"hypothesis_swap_max_iterations must be 0-50, got {swap_iters}")

        # Validate emit_intermediate_hypotheses (smart-selection forward-greedy prefix emission)
        emit_intermediate = config.get('emit_intermediate_hypotheses', True)
        if not isinstance(emit_intermediate, bool):
            raise ValueError(f"emit_intermediate_hypotheses must be a boolean, got {type(emit_intermediate).__name__}")
        config['emit_intermediate_hypotheses'] = emit_intermediate

        return config
    except Exception as e:
        print(f"Error loading/validating config: {e}")
        sys.exit(1)


def display_detailed_config(config: Dict) -> bool:
    """Display detailed configuration with file info"""
    print(f"\n{'='*70}")
    print(f"LyRA v2.1 - Configuration Review")
    print(f"{'='*70}")

    # Input catalogs
    print(f"INPUT CATALOGS ({len(config['catalog_files'])}):")
    for i, file_path in enumerate(config['catalog_files']):
        if os.path.exists(file_path):
            size_mb = os.path.getsize(file_path) / (1024*1024)
            print(f"  {i+1}. {file_path} ({size_mb:.1f} MB)")
        else:
            print(f"  {i+1}. {file_path} [FILE NOT FOUND]")

    # Processing parameters
    print(f"\nPROCESSING PARAMETERS:")
    print(f"  • Position errors: {config['position_errors']}")
    print(f"  • Angular resolutions: {config.get('angular_resolutions', 'Not specified')}")
    print(f"  • HEALPix nside: {config['healpix_nside']}")
    print(f"  • Local density estimator: {config.get('density_estimator', 'pixel')}"
          + (f" (p < {config.get('density_split_p', 0.0027)}, cap {config.get('density_cap_factor', 10.0)} x median pos_error)"
             if config.get('density_estimator', 'pixel') == 'split' else ""))
    print(f"  • Search radius multiplier: {config['search_radius_multiplier']}")
    print(f"  • Acceptance threshold (Phase 3, match_probability): {config['acceptance_threshold']}")
    print(f"  • UNSURE flag: structural (evaluated but unmatched); no threshold")
    print(f"  • Photo-skip threshold (B_phot early-exit, posterior_pos_only): {config['photo_skip_threshold']}")
    print(f"  • CPU cores: {config['n_cpus']}")
    print(f"  • Min Bayes factor threshold (B_pos early-exit): {config['min_bayes_factor_threshold']}")

    # Magnitude averaging settings
    print(f"\nMAGNITUDE/FLUX COLUMNS (per catalog):")
    for i, mag_cols in enumerate(config.get('magnitude_columns', [])):
        cat_name = os.path.basename(config['catalog_files'][i]) if i < len(config['catalog_files']) else f"Catalog {i+1}"
        print(f"  Catalog {i+1} ({cat_name}): {mag_cols}")
    print(f"\nMAGNITUDE/FLUX AVERAGING:")
    print(f"  • Weighting fallback: {config.get('averaging_fallback', 'equal')}")
    if config.get('averaging_fallback') == 'catalog_weights':
        print(f"  • Catalog weights: {config.get('catalog_averaging_weights', [])}")
    n_output_cols = sum(len(cols) for cols in config.get('output_columns', []))
    n_error_cols = sum(len(cols) for cols in config.get('output_column_errors', []) if cols)
    print(f"  • Output columns: {n_output_cols} total across all catalogs")
    print(f"  • Error columns available: {n_error_cols}")
    print(f"  • Magnitude method: flux-space averaging")

    # Smart Catalog Selection settings
    print(f"\nSMART CATALOG SELECTION:")
    print(f"  • Activation threshold: >{config.get('smart_catalog_selection_threshold', 6)} catalogs")
    print(f"  • Max n-way match: {config.get('max_n_way_match', 100)}")
    print(f"  • Candidates per catalog: {config.get('candidates_per_catalog', 3)}")
    print(f"  • Swap refinement iterations: up to {config.get('hypothesis_swap_max_iterations', 5)}")

    # Output settings
    print(f"\nOUTPUT:")
    print(f"  • Directory: {config['output_dir']}")
    print(f"  • Primary format: Parquet")
    print(f"  • Export CSV: {config.get('export_csv', True)}")
    print(f"{'='*70}")

    timeout = config.get('auto_accept_timeout', 0)
    if timeout > 0:
        print(f"\nProceed with these settings? (Y/n) [auto-accept in {timeout}s]: ", end='', flush=True)
        ready, _, _ = select.select([sys.stdin], [], [], timeout)
        if ready:
            response = sys.stdin.readline().strip().lower()
        else:
            print("Y (auto-accepted)")
            response = 'y'
    else:
        response = input("\nProceed with these settings? (Y/n): ").strip().lower()
    return response in ['y', 'yes', '']


# ================== STRUCTURED ARRAY DEFINITIONS FOR MEMORY OPTIMIZATION ==================
def create_source_dtype(config: Dict) -> np.dtype:
    """Create dynamic SOURCE_DTYPE with magnitude columns based on config"""
    base_fields = [
        ('ra', 'f8'),           # Right ascension
        ('dec', 'f8'),          # Declination
        ('pos_error', 'f8'),    # Position error in arcseconds
        ('catalog_id', 'i4'),   # Catalog identifier (int32)
        ('source_id', 'i8'),    # Source identifier (int64)
        ('pixel', 'i4'),        # HEALPix pixel (int32)
        ('original_index', 'i8') # Original index in catalog
    ]

    added_fields = set()

    # Add magnitude columns from magnitude_columns (used in B_phot)
    for catalog_mags in config['magnitude_columns']:
        for mag_col in catalog_mags:
            field_name = f'mag_{mag_col}'
            if field_name not in added_fields:
                base_fields.append((field_name, 'f4'))
                added_fields.add(field_name)

    # Add output columns (for final output, may overlap with magnitude_columns)
    for catalog_cols in config.get('output_columns', []):
        for col in catalog_cols:
            field_name = f'mag_{col}'
            if field_name not in added_fields:
                base_fields.append((field_name, 'f4'))
                added_fields.add(field_name)

    # Add error columns for weighted averaging
    for catalog_errors in config.get('output_column_errors', []):
        for err_col in catalog_errors:
            if err_col:  # Skip empty strings
                field_name = f'err_{err_col}'
                if field_name not in added_fields:
                    base_fields.append((field_name, 'f4'))
                    added_fields.add(field_name)

    return np.dtype(base_fields)


def structured_array_to_dict_list(structured_array: np.ndarray) -> List[Dict]:
    """Convert structured array back to list of dictionaries when needed"""
    if len(structured_array) == 0:
        return []

    dict_list = []
    for i in range(len(structured_array)):
        source_dict = {
            'ra': float(structured_array[i]['ra']),
            'dec': float(structured_array[i]['dec']),
            'pos_error': float(structured_array[i]['pos_error']),
            'catalog_id': int(structured_array[i]['catalog_id']),
            'source_id': int(structured_array[i]['source_id']),
            'pixel': int(structured_array[i]['pixel']),
            'original_index': int(structured_array[i]['original_index'])
        }

        for field_name in structured_array.dtype.names:
            if field_name.startswith('mag_'):
                mag_value = float(structured_array[i][field_name])
                if not np.isnan(mag_value):
                    original_mag_name = field_name[4:]  # Remove 'mag_' prefix
                    source_dict[original_mag_name] = mag_value
            elif field_name.startswith('err_'):
                err_value = float(structured_array[i][field_name])
                if not np.isnan(err_value):
                    original_err_name = field_name[4:]  # Remove 'err_' prefix
                    source_dict[original_err_name] = err_value  # Use original name directly

        dict_list.append(source_dict)

    return dict_list


# ================== CATALOG LOADING AND HEALPIX ORGANIZATION ==================

def remove_duplicate_sources(df: pd.DataFrame, catalog_id: int, file_path: str) -> pd.DataFrame:
    """
    Remove duplicate sources from a catalog based on exact (RA, Dec) match.

    Duplicates are detected when two sources have identical RA and Dec coordinates.
    The first occurrence is kept, subsequent duplicates are removed.
    A warning is logged if duplicates are found.

    Args:
        df: Input catalog DataFrame (must have 'ra' and 'dec' columns)
        catalog_id: Catalog index for logging
        file_path: File path for logging

    Returns:
        DataFrame with duplicates removed
    """
    n_before = len(df)

    # Find duplicates based on exact RA and Dec match
    dup_mask = df.duplicated(subset=['ra', 'dec'], keep='first')
    n_duplicates = dup_mask.sum()

    if n_duplicates > 0:
        # Log warning with details
        print(f"  ⚠️  WARNING: Found {n_duplicates} duplicate coordinates in catalog {catalog_id + 1}")
        print(f"      Removing duplicates, keeping first occurrence")

        # Show some examples (up to 5)
        dup_examples = df[dup_mask][['ra', 'dec']].head(5)
        for _, row in dup_examples.iterrows():
            print(f"      - Duplicate at RA={row['ra']:.6f}, Dec={row['dec']:.6f}")
        if n_duplicates > 5:
            print(f"      ... and {n_duplicates - 5} more")

        # Remove duplicates
        df = df[~dup_mask].copy()
        df.reset_index(drop=True, inplace=True)
        print(f"      Kept {len(df)} sources (removed {n_duplicates})")

    return df


def load_catalogs(config: Dict) -> List[pd.DataFrame]:
    """Load all catalogs specified in configuration"""
    catalogs = []
    log_conversions = []
    log10_converted_columns = set()

    # Collect all magnitude columns (for B_phot)
    mag_cols_all = [col for group in config['magnitude_columns'] for col in group]

    # Collect all output columns (for final output, may overlap)
    output_cols_all = [col for group in config.get('output_columns', []) for col in group]

    # Collect all error columns (for weighted averaging)
    error_cols_all = [col for group in config.get('output_column_errors', []) for col in group if col]

    # Combined set of all columns to load
    all_data_cols = set(mag_cols_all) | set(output_cols_all) | set(error_cols_all)

    for i, file_path in enumerate(config['catalog_files']):
        print(f"Loading catalog {i+1}: {file_path}")
        
        df = read_catalog(file_path)
        if len(df) == 0:
            print(f"WARNING: Catalog {file_path} has zero sources, skipping")
            continue
        
        # Standardize column names
        ra_col = config['ra_columns'][i]
        dec_col = config['dec_columns'][i]
        
        if ra_col not in df.columns:
            raise ValueError(f"RA column '{ra_col}' not found in {file_path}")
        if dec_col not in df.columns:
            raise ValueError(f"DEC column '{dec_col}' not found in {file_path}")
        
        # Add catalog metadata
        df['catalog_id'] = i
        df['ra'] = df[ra_col]
        df['dec'] = df[dec_col]

        # Remove duplicate sources (exact RA/Dec match)
        df = remove_duplicate_sources(df, i, file_path)

        # Assign source_id AFTER duplicate removal
        df['source_id'] = range(len(df))

        # Optionally retain real catalog IDs for output
        if config.get('use_catalog_ids', False):
            id_col = (config.get('id_columns') or [])[i] if i < len(config.get('id_columns') or []) else None
            if id_col and id_col in df.columns:
                df['real_id'] = df[id_col].astype(str)

        # Handle position errors
        pos_err = config['position_errors'][i]
        if isinstance(pos_err, str):
            # Column name
            if pos_err not in df.columns:
                raise ValueError(f"Position error column '{pos_err}' not found in {file_path}")
            df['pos_error'] = df[pos_err]
        else:
            # Fixed value
            df['pos_error'] = pos_err

        # Sanitize invalid position errors (NaN/inf/<=0) ONCE at ingestion so
        # every downstream consumer (B_pos, weighted-mean position, released
        # pos_error) sees the same value. Zeros in input error columns mean
        # "error not measured", not "perfect position" — without this guard
        # they reach the inverse-variance weights as sigma=1e-10 and anchor
        # merged positions to the worst-measured constituent.
        # Fallback: median of the catalog's own valid errors (self-calibrating,
        # right scale by construction); if the whole column is invalid, the
        # catalog's angular resolution as a conservative last resort.
        df['pos_error'] = pd.to_numeric(df['pos_error'], errors='coerce')
        bad_pos = ~np.isfinite(df['pos_error']) | (df['pos_error'] <= 0)
        if bad_pos.any():
            valid_pos = df.loc[~bad_pos, 'pos_error']
            if len(valid_pos) > 0:
                pos_fallback = float(valid_pos.median())
                fallback_desc = 'median of valid errors'
            else:
                pos_fallback = float(config['angular_resolutions'][i])
                fallback_desc = 'catalog angular resolution'
            print(f"  [warning] {int(bad_pos.sum())} invalid pos_error values "
                  f"(NaN/inf/<=0) — replaced with {pos_fallback:.3g} arcsec "
                  f"({fallback_desc})")
            df.loc[bad_pos, 'pos_error'] = pos_fallback

        # Filter to keep only needed columns
        keep_cols = ['ra', 'dec', 'pos_error', 'catalog_id', 'source_id']
        if 'real_id' in df.columns:
            keep_cols.append('real_id')
        data_cols_present = [col for col in all_data_cols if col in df.columns]
        keep_cols.extend(data_cols_present)

        # Check if magnitude/flux columns need log scaling (only for non-error columns)
        mag_and_output_cols = set(mag_cols_all) | set(output_cols_all)
        for col in data_cols_present:
            if col in error_cols_all:
                continue  # Don't log-scale error columns
            values = df[col].dropna()
            if len(values) > 0:
                # Check if majority of values are between 0 and 1
                fraction_small = np.sum((values > 0) & (values < 1)) / len(values)
                if fraction_small > 0.5:  # If majority are <1
                    conversion_msg = f"Catalog {i+1} ({file_path}): Converting {col} to log10 scale (majority of values <1)"
                    log_conversions.append(conversion_msg)
                    log10_converted_columns.add(col)
                    print(f"  Converting {col} to log10 scale (majority of values <1)")
                    df[col] = df[col].apply(lambda x: np.log10(x) if pd.notna(x) and x > 0 else x)
        
        df = df[keep_cols]
        catalogs.append(df)
        print(f"  Loaded {len(df)} sources")
    
    return catalogs, log_conversions, log10_converted_columns

def process_catalog(catalog: pd.DataFrame, nside: int, config: Dict, source_dtype: np.dtype) -> Dict[int, np.ndarray]:
    """Process a single catalog into HEALPix pixels with structured arrays"""
    healpix = HEALPix(nside=nside, order='ring', frame='icrs')
    pixels = healpix.lonlat_to_healpix(Longitude(catalog['ra'].values, unit=u.deg),
                                        Latitude(catalog['dec'].values, unit=u.deg))

    # Group sources by pixel efficiently
    pixel_groups = defaultdict(list)

    ra_vals = catalog['ra'].values
    dec_vals = catalog['dec'].values
    pos_error_vals = catalog['pos_error'].values
    catalog_id_vals = catalog['catalog_id'].values
    source_id_vals = catalog['source_id'].values

    # Get magnitude columns for this catalog (using first row to determine catalog_id)
    catalog_id_int = int(catalog_id_vals[0])
    if 0 <= catalog_id_int < len(config['magnitude_columns']):
        mag_cols = config['magnitude_columns'][catalog_id_int]
    else:
        print(f"Warning: Invalid catalog_id {catalog_id_int}, skipping magnitude columns")
        mag_cols = []

    # Pre-extract magnitude columns as arrays
    mag_arrays = {}
    for col in mag_cols:
        if col in catalog.columns:
            mag_arrays[col] = catalog[col].values

    # Build source dictionaries with direct array access
    for idx, pixel in enumerate(pixels):
        pixel_int = int(pixel)
        source_data = {
            'ra': ra_vals[idx],
            'dec': dec_vals[idx],
            'pos_error': pos_error_vals[idx],
            'catalog_id': catalog_id_vals[idx],
            'source_id': source_id_vals[idx],
            'pixel': pixel_int,
            'original_index': idx
        }

        # Add magnitude columns
        for col, mag_array in mag_arrays.items():
            source_data[col] = mag_array[idx]

        pixel_groups[pixel_int].append(source_data)

    # Convert to structured arrays
    local_surface = {}
    for pixel_id, source_list in pixel_groups.items():
        n_sources = len(source_list)
        structured_array = np.empty(n_sources, dtype=source_dtype)

        for i, source_data in enumerate(source_list):
            # Set basic fields (correct dictionary access)
            structured_array[i]['ra'] = source_data['ra']
            structured_array[i]['dec'] = source_data['dec']
            structured_array[i]['pos_error'] = source_data['pos_error']
            structured_array[i]['catalog_id'] = source_data['catalog_id']
            structured_array[i]['source_id'] = source_data['source_id']
            structured_array[i]['pixel'] = source_data['pixel']
            structured_array[i]['original_index'] = source_data['original_index']

            # Set magnitude and error fields (initialize with NaN, then populate if available)
            for field_name in structured_array.dtype.names:
                if field_name.startswith('mag_'):
                    structured_array[i][field_name] = np.nan
                    original_mag_name = field_name[4:]  # Remove 'mag_' prefix
                    if original_mag_name in source_data:
                        structured_array[i][field_name] = source_data[original_mag_name]
                elif field_name.startswith('err_'):
                    structured_array[i][field_name] = np.nan
                    original_err_name = field_name[4:]  # Remove 'err_' prefix
                    if original_err_name in source_data:
                        structured_array[i][field_name] = source_data[original_err_name]

        local_surface[pixel_id] = structured_array

    return local_surface


def create_healpix_surface(catalogs: List[pd.DataFrame], nside: int, config: Dict, source_dtype: np.dtype, max_cpus: int = 1) -> Dict[int, np.ndarray]:
    """Organize sources into HEALPix pixels using structured arrays"""

    if max_cpus == 1:
        surfaces = [process_catalog(cat, nside, config, source_dtype) for cat in tqdm(catalogs, desc="Processing catalogs (serial)")]
    else:
        worker = partial(process_catalog, nside=nside, config=config, source_dtype=source_dtype)
        with ProcessPoolExecutor(max_workers=max_cpus, initializer=_set_pdeathsig) as executor:
            surfaces = list(tqdm(executor.map(worker, catalogs), total=len(catalogs), desc="Processing catalogs (parallel)"))

    # Merge structured arrays efficiently
    merged_surface = {}
    for surface in surfaces:
        for pix, structured_array in surface.items():
            if pix in merged_surface:
                # Concatenate structured arrays
                merged_surface[pix] = np.concatenate([merged_surface[pix], structured_array])
            else:
                merged_surface[pix] = structured_array

    return merged_surface


# ================== SPATIAL GROUPING ================== 
def form_spatial_groups(sources_by_pixel, config):
    """
    Enhanced spatial grouping with overlapping boundaries to prevent runaway chains.
    Parameters automatically derived from search radius.
    """
    # Compute max pair search radius: multiplier * sqrt(sigma_1^2 + sigma_2^2)
    angular_resolutions = config.get('angular_resolutions')
    search_radius_multiplier = config.get('search_radius_multiplier', 2.0)
    sorted_resolutions = sorted(angular_resolutions, reverse=True)
    if len(sorted_resolutions) >= 2:
        search_radius_arcsec = search_radius_multiplier * math.sqrt(sorted_resolutions[0]**2 + sorted_resolutions[1]**2)
    else:
        search_radius_arcsec = search_radius_multiplier * sorted_resolutions[0]

    # Auto-calculate parameters from search radius
    spatial_group_extent_multiplier = config.get('spatial_group_extent_multiplier', 2.5)
    max_group_extent_arcsec = spatial_group_extent_multiplier * search_radius_arcsec

    all_groups = []
    total_sources = 0

    for pixel_id, pixel_sources in sources_by_pixel.items():
        if not pixel_sources:
            continue

        total_sources += len(pixel_sources)
        buffered_sources = list(pixel_sources) # Add buffer zone sources from neighboring pixels
        neighboring_pixels = get_healpix_neighbors(pixel_id, config['healpix_nside']) # Get neighboring pixels

        all_neighbor_sources = [] # Collect all neighbor sources
        for neighbor_pixel in neighboring_pixels:
            if neighbor_pixel in sources_by_pixel:
                all_neighbor_sources.extend(sources_by_pixel[neighbor_pixel])

        if all_neighbor_sources and pixel_sources:
            pixel_coords = np.array([[s['ra'], s['dec']] for s in pixel_sources])
            neighbor_coords = np.array([[s['ra'], s['dec']] for s in all_neighbor_sources])

            # Vectorized buffer zone calculation using Vincenty formula
            unique_neighbor_indices = set()
            for i in range(len(pixel_coords)):
                separations = angular_separation(
                    pixel_coords[i, 0], pixel_coords[i, 1],
                    neighbor_coords[:, 0], neighbor_coords[:, 1]
                )
                within_radius = np.where(np.atleast_1d(separations) <= search_radius_arcsec)[0]
                unique_neighbor_indices.update(within_radius)

            for idx in unique_neighbor_indices:
                buffered_sources.append(all_neighbor_sources[idx])

        # Remove duplicates while preserving order
        seen_ids = set()
        unique_sources = []
        for source in buffered_sources:
            source_key = (source['catalog_id'], source['source_id'])
            if source_key not in seen_ids:
                seen_ids.add(source_key)
                unique_sources.append(source)

        # Form overlapping groups within this pixel
        enhanced_groups = form_extent_limited_components_optimized(
            unique_sources, config, max_group_extent_arcsec)
    
        pixel_groups = enhanced_groups  # Extract source groups for backwards compatibility
        all_groups.extend(pixel_groups)

    # Filter out single-source groups
    multi_source_groups = [group for group in all_groups if len(group['sources']) > 1]

    return multi_source_groups


def form_extent_limited_components_optimized(sources, config, max_extent):
    """
    Create connected components using query_pairs + union-find (45-90× speedup)
    """
    if len(sources) <= 1:
        return [{'sources': sources}] if sources else []

    # Calculate max pair search radius for coarse KD-tree query
    max_pair_radius_arcsec = get_catalog_appropriate_radius(sources, config)
    angular_resolutions = config.get('angular_resolutions')
    multiplier = config.get('search_radius_multiplier', 3.0)

    # Convert celestial coordinates to 3D Cartesian for cKDTree
    cartesian_coords = build_cartesian_coords(sources)

    # Coarse filter: find all pairs within max pair radius
    max_chord_distance = angular_to_chord_distance(max_pair_radius_arcsec)
    tree = cKDTree(cartesian_coords)
    all_pairs = tree.query_pairs(max_chord_distance, output_type='ndarray')

    # Filter: cross-catalog only + per-catalog-pair radius
    if len(all_pairs) > 0:
        catalog_ids = np.array([s['catalog_id'] for s in sources])
        cross_catalog_mask = catalog_ids[all_pairs[:, 0]] != catalog_ids[all_pairs[:, 1]]
        pairs = all_pairs[cross_catalog_mask]

        # Per-pair radius filtering: r_AB = multiplier * sqrt(sigma_A^2 + sigma_B^2)
        if len(pairs) > 0:
            res = np.array(angular_resolutions, dtype=np.float64)
            cat_a = catalog_ids[pairs[:, 0]]
            cat_b = catalog_ids[pairs[:, 1]]
            pair_radii = multiplier * np.sqrt(res[cat_a]**2 + res[cat_b]**2)
            pair_chord_limits = angular_to_chord_distance(pair_radii)
            actual_chords = np.linalg.norm(
                cartesian_coords[pairs[:, 0]] - cartesian_coords[pairs[:, 1]], axis=1)
            pairs = pairs[actual_chords <= pair_chord_limits]
    else:
        pairs = all_pairs

    # Get connected components
    if len(pairs) == 0:
        return [{'sources': [source]} for source in sources]  # All isolated

    components = union_find_components(pairs, len(sources))

    # Apply extent limiting to each component
    final_groups = []
    for component_indices in components:
        if len(component_indices) <= 1:
            final_groups.append([sources[i] for i in component_indices])
            continue

        component_sources = [sources[i] for i in component_indices]

        # Check if component exceeds extent limit
        component_extent = calculate_group_extent(component_sources)

        if component_extent <= max_extent:
            # Component is within limits
            final_groups.append(component_sources)
        else:
            # Split oversized component using agglomerative clustering
            # This ensures spatially close sources stay together
            split_groups = split_component_by_clustering(
                component_sources, max_extent, config
            )
            final_groups.extend(split_groups)

    # Wrap groups in dict format for compatibility with callers
    enhanced_groups = []
    for group_sources in final_groups:
        enhanced_groups.append({
            'sources': group_sources,
        })

    return enhanced_groups

def calculate_group_extent(sources):
    """Calculate spatial extent of a group of sources"""
    if len(sources) <= 1:
        return 0.0

    ras = [s['ra'] for s in sources]
    decs = [s['dec'] for s in sources]

    # Apply cosine correction for RA span (circular: handle 0°/360° wraparound)
    mean_dec = np.mean(decs)
    ra_span_direct = max(ras) - min(ras)
    ra_span = min(ra_span_direct, 360.0 - ra_span_direct) * np.cos(np.radians(mean_dec))
    dec_span = (max(decs) - min(decs))

    return max(ra_span, dec_span) * 3600  # in arcseconds


def compute_error_weighted_distances(sources: List[Dict]) -> np.ndarray:
    """
    Compute error-weighted pairwise distances: d_eff = θ / √(σ_i² + σ_j²)

    This accounts for heterogeneous position errors across catalogs.
    Returns condensed distance matrix for use with scipy.cluster.hierarchy.
    """
    n = len(sources)
    if n <= 1:
        return np.array([])

    ras = np.array([s['ra'] for s in sources])
    decs = np.array([s['dec'] for s in sources])
    sigmas = np.array([s['pos_error'] for s in sources])
    # Compute condensed distance matrix using Vincenty formula
    n_pairs = n * (n - 1) // 2
    distances = np.zeros(n_pairs)

    idx = 0
    for i in range(n - 1):
        # Angular separations from source i to all sources j > i
        seps = angular_separation(ras[i], decs[i], ras[i+1:], decs[i+1:])
        seps = np.atleast_1d(seps)
        # Combined position errors
        sigma_combined = np.sqrt(sigmas[i]**2 + sigmas[i+1:]**2)
        sigma_combined = np.atleast_1d(sigma_combined)
        # Guard against division by zero
        sigma_combined = np.maximum(sigma_combined, 1e-10)
        # Error-weighted distance (in units of sigma)
        distances[idx:idx+len(seps)] = seps / sigma_combined
        idx += len(seps)

    return distances


def split_component_by_clustering(sources: List[Dict], max_extent: float,
                                   config: Dict) -> List[List[Dict]]:
    """
    Split oversized component using agglomerative clustering with error-weighted distances.

    This ensures spatially close sources stay together regardless of traversal order.
    Uses complete linkage to bound maximum pairwise distance within each cluster.

    Args:
        sources: List of source dictionaries with ra, dec, pos_error
        max_extent: Maximum allowed spatial extent in arcseconds
        config: Configuration dictionary

    Returns:
        List of source groups, each within the extent limit
    """
    n = len(sources)
    if n <= 1:
        return [sources] if sources else []

    # For very small groups, no splitting needed
    if n <= 3:
        if calculate_group_extent(sources) <= max_extent:
            return [sources]

    # Compute error-weighted distances
    # This respects position uncertainties: X-ray (15") vs VHS (0.1")
    distances = compute_error_weighted_distances(sources)

    # Handle edge case: all distances are zero or invalid
    if len(distances) == 0 or not np.any(np.isfinite(distances)):
        return [sources]

    # Replace any invalid values with large distance
    distances = np.where(np.isfinite(distances), distances, 100.0)

    # Agglomerative clustering with complete linkage
    # Complete linkage ensures max distance within cluster is minimized
    try:
        Z = linkage(distances, method='complete')
    except Exception:
        # Fallback: return as single group
        return [sources]

    # Find optimal cut level that respects extent limit
    # Start with a generous sigma threshold and tighten if needed
    sigma_threshold = 5.0  # Start at 5-sigma

    while sigma_threshold >= 1.0:
        try:
            labels = fcluster(Z, t=sigma_threshold, criterion='distance')
        except Exception:
            sigma_threshold -= 0.5
            continue

        # Group sources by cluster label
        groups_dict = defaultdict(list)
        for i, label in enumerate(labels):
            groups_dict[label].append(sources[i])

        groups = list(groups_dict.values())

        # Check if all groups are within extent limit
        all_within_limit = True
        for group in groups:
            if calculate_group_extent(group) > max_extent:
                all_within_limit = False
                break

        if all_within_limit:
            return groups

        # Tighten threshold
        sigma_threshold -= 0.5

    # If we couldn't satisfy extent limit, recursively split the largest groups
    final_groups = []
    for group in groups:
        if calculate_group_extent(group) > max_extent and len(group) > 3:
            # Recursive split with tighter threshold
            sub_groups = split_component_by_clustering(group, max_extent, config)
            final_groups.extend(sub_groups)
        else:
            final_groups.append(group)

    return final_groups


def get_healpix_neighbors(pixel_id, nside):
    """
    Get neighboring HEALPix pixels for buffer zone creation using proper astropy method.
    
    This function correctly handles HEALPix sphere topology, unlike simple offset-based
    approaches which fail because pixel_id+1 may not be geometrically adjacent on the sphere.
    
    Args:
        pixel_id (int): HEALPix pixel identifier
        nside (int): HEALPix resolution parameter (npix = 12*nside²)
    
    Returns:
        array: Array of up to 8 neighboring pixel IDs (may contain -1 for pixels at edges)
    
    Note:
        Returns -1 for neighbors that don't exist (e.g., at sphere boundaries in nested scheme).
        Caller should filter out -1 values.
    """
    # Create HEALPix instance with proper configuration
    healpix = HEALPix(nside=nside, order='ring', frame='icrs')

    # Use proper HEALPix neighbor finding (handles sphere topology correctly)
    neighbors = healpix.neighbours(pixel_id)

    # Filter out invalid neighbors (-1 indicates no neighbor at that position)
    valid_neighbors = [n for n in neighbors if n != -1]

    return valid_neighbors


def get_pixel_with_boundary_buffer(pixel_id: int, pixel_sources: np.ndarray, 
                                healpix_surface: Dict, config: Dict) -> List[Dict]:
    """Add boundary buffer sources from neighbor pixels using structured arrays"""

    if len(pixel_sources) == 0:
        return []

    # Get HEALPix neighbors
    nside = config['healpix_nside']
    healpix = HEALPix(nside=nside, order='ring', frame='icrs')

    neighbor_pixels = healpix.neighbours(pixel_id)
    valid_neighbors = [p for p in neighbor_pixels if p != -1 and p in healpix_surface]

    # Convert current pixel sources to dict list for compatibility
    extended_sources = structured_array_to_dict_list(pixel_sources)

    # Calculate buffer distance  
    search_radius = get_catalog_appropriate_radius(extended_sources, config)

    # Add boundary sources from neighbors
    for neighbor_pixel in valid_neighbors:
        neighbor_array = healpix_surface[neighbor_pixel]

        if len(neighbor_array) > 0 and len(pixel_sources) > 0:
            # Extract coordinates for current pixel
            current_ra = pixel_sources['ra']
            current_dec = pixel_sources['dec']

            # Efficient vectorized distance calculation
            neighbor_coords = np.column_stack([neighbor_array['ra'], neighbor_array['dec']])
            current_coords = np.column_stack([current_ra, current_dec])

            # Vectorized buffer zone calculation using Vincenty formula
            unique_neighbor_indices = set()
            for i in range(len(current_coords)):
                separations = angular_separation(
                    current_coords[i, 0], current_coords[i, 1],
                    neighbor_coords[:, 0], neighbor_coords[:, 1]
                )
                within_radius = np.where(np.atleast_1d(separations) <= search_radius)[0]
                unique_neighbor_indices.update(within_radius)

            # Add neighbors that are within radius, avoiding duplicates
            added_source_ids = {(s['catalog_id'], s['source_id']) for s in extended_sources}

            for idx in unique_neighbor_indices:
                neighbor_source = neighbor_array[idx]
                source_key = (int(neighbor_source['catalog_id']), int(neighbor_source['source_id']))

                # Only add if not already present
                if source_key not in added_source_ids:
                    neighbor_dict = {
                        'ra': float(neighbor_source['ra']),
                        'dec': float(neighbor_source['dec']),
                        'pos_error': float(neighbor_source['pos_error']),
                        'catalog_id': int(neighbor_source['catalog_id']),
                        'source_id': int(neighbor_source['source_id']),
                        'pixel': int(neighbor_source['pixel']),
                        'original_index': int(neighbor_source['original_index'])
                    }
                    extended_sources.append(neighbor_dict)
                    added_source_ids.add(source_key)


    return extended_sources


def create_all_spatial_groups(healpix_surface: Dict[int, np.ndarray], config: Dict) -> List[List[Dict]]:
    """
    Group sources spatially using HEALPix pixels + spatial indexing within pixels
    """
    print("Creating spatial groups using HEALPix + spatial indexing...")

    all_groups = []

    # Process each HEALPix pixel independently using spatial indexing
    if config['n_cpus'] == 1:
        # Serial processing
        for pixel_id, pixel_sources_array in tqdm(healpix_surface.items(), desc="Processing HEALPix pixels (serial)"):
            # Convert structured array to dict list for spatial grouping
            pixel_sources = structured_array_to_dict_list(pixel_sources_array)
            
            # Add boundary buffer sources
            extended_sources = get_pixel_with_boundary_buffer(pixel_id, pixel_sources_array, healpix_surface, config)

            # Form groups with buffer sources
            pixel_dict = {pixel_id: extended_sources}
            enhanced_pixel_groups = form_spatial_groups(pixel_dict, config)

            # Keep only groups that contain sources from current pixel (avoid duplicates)
            current_pixel_source_ids = {(s['catalog_id'], s['source_id']) for s in pixel_sources}
            
            for enhanced_group in enhanced_pixel_groups:
                # Always expect dict format with sources
                group_sources = enhanced_group['sources']
                group_source_ids = {(s['catalog_id'], s['source_id']) for s in group_sources}
                # Keep group if it contains at least one source from current pixel
                if group_source_ids & current_pixel_source_ids:
                    all_groups.append(group_sources)  # Just append the sources list
    
    else: # Parallel processing
        # Pre-compute boundary buffers serially so workers carry no shared state.
        # This avoids pickling healpix_surface into every task (or into every worker),
        # and works correctly on both Linux (fork) and macOS (spawn).
        pixel_tasks = []
        for pixel_id, pixel_sources_array in tqdm(healpix_surface.items(),
                                                   desc="Pre-computing boundary buffers"):
            extended_sources = get_pixel_with_boundary_buffer(
                pixel_id, pixel_sources_array, healpix_surface, config)
            pixel_tasks.append((pixel_id, pixel_sources_array, extended_sources, config))

        chunksize = max(1, len(pixel_tasks) // (config['n_cpus'] * 16))
        with ProcessPoolExecutor(max_workers=config['n_cpus'], initializer=_set_pdeathsig) as executor:
            for pixel_groups in tqdm(
                executor.map(process_pixel_with_spatial_indexing, pixel_tasks,
                             chunksize=chunksize),
                total=len(pixel_tasks),
                desc="Processing HEALPix pixels (parallel)"
            ):
                all_groups.extend(pixel_groups)

    return all_groups


def process_pixel_with_spatial_indexing(args):
    """Process single HEALPix pixel using spatial indexing with boundary buffers"""
    pixel_id, pixel_sources_array, extended_sources, config = args

    # Convert structured array to dict list for spatial grouping
    pixel_sources = structured_array_to_dict_list(pixel_sources_array)

    # Form groups with buffer sources
    pixel_dict = {pixel_id: extended_sources}
    enhanced_pixel_groups = form_spatial_groups(pixel_dict, config)

    # Keep only groups that contain sources from current pixel (avoid duplicates)
    current_pixel_source_ids = {(s['catalog_id'], s['source_id']) for s in pixel_sources}
    filtered_groups = []

    for enhanced_group in enhanced_pixel_groups:
        group_sources = enhanced_group['sources']
        group_source_ids = {(s['catalog_id'], s['source_id']) for s in group_sources}
        if group_source_ids & current_pixel_source_ids:
            filtered_groups.append(group_sources)  # Just return sources list

    return filtered_groups



# ================== BAYESIAN MATCHING ================== 
def get_catalog_appropriate_radius(sources, config):
    """Calculate max pair search radius for the catalogs present in this group.

    Uses r = multiplier * sqrt(sigma_1^2 + sigma_2^2) where sigma_1, sigma_2
    are the two largest angular resolutions among catalogs present.
    This is the upper bound for any catalog pair in the group.
    """
    catalog_ids = set(s['catalog_id'] for s in sources)
    angular_resolutions = config.get('angular_resolutions')
    multiplier = config.get('search_radius_multiplier', 3.0)

    # Collect resolutions for catalogs actually present
    relevant_resolutions = []
    for cat_id in catalog_ids:
        if cat_id < len(angular_resolutions):
            relevant_resolutions.append(angular_resolutions[cat_id])

    if len(relevant_resolutions) >= 2:
        # Max pair radius: sqrt of two largest resolutions squared
        relevant_resolutions.sort(reverse=True)
        return multiplier * math.sqrt(relevant_resolutions[0]**2 + relevant_resolutions[1]**2)
    elif relevant_resolutions:
        return multiplier * relevant_resolutions[0]
    else:
        return multiplier * 1.0  # fallback


def estimate_coverage_adaptive_subdivision(cat_sources, nside):
    """
    NOT USED since 2026-10-02 (densities are now n / pixel area; see
    precompute_pixel_densities_and_coverage). Kept for reference only.

    Estimate area covered by catalog sources within a pixel using adaptive HEALPix subdivision
    
    Strategy:
    - 1 source: Use position error (3-sigma radius)
    - 2-5 sources: Coarse subdivision (2×) → 4 sub-pixels
    - 6-50 sources: Medium subdivision (4×) → 16 sub-pixels
    - >50 sources: Fine subdivision (8×) → 64 sub-pixels
    
    Args:
        cat_sources: Structured array of sources from one catalog
        pixel_id: HEALPix pixel ID
        nside: HEALPix nside parameter
    
    Returns:
        Estimated coverage area in steradians
    """
    n_sources = len(cat_sources)
    pixel_area_sr = 4 * np.pi / (12 * nside**2)

    if n_sources == 0:
        return 0.0

    # Single source: use position error for circular coverage
    if n_sources == 1:
        pos_error_arcsec = cat_sources['pos_error'][0]
        pos_error_rad = np.radians(pos_error_arcsec / 3600.0)
        # 3-sigma radius coverage
        coverage_radius_rad = 3 * pos_error_rad
        coverage_sr = np.pi * coverage_radius_rad**2
        return min(coverage_sr, pixel_area_sr)

    # Multiple sources: adaptive subdivision
    # Choose subdivision level based on source count
    if n_sources <= 5:
        subdivision = 2   # 4 sub-pixels (coarse)
    elif n_sources <= 50:
        subdivision = 4   # 16 sub-pixels (medium)
    else:
        subdivision = 8   # 64 sub-pixels (fine)

    # Subdivide pixel
    sub_nside = nside * subdivision
    n_subpixels = subdivision**2
    hp_sub = HEALPix(nside=sub_nside, order='ring')

    # Map sources to sub-pixel IDs directly from RA/Dec
    sub_pixel_ids = hp_sub.lonlat_to_healpix(
        cat_sources['ra'] * u.degree,
        cat_sources['dec'] * u.degree
    )

    # Count unique sub-pixels containing sources
    n_covered_subpixels = len(np.unique(sub_pixel_ids))

    # Calculate coverage fraction
    coverage_fraction = n_covered_subpixels / n_subpixels

    # Return covered area
    return coverage_fraction * pixel_area_sr

def precompute_pixel_densities_and_coverage(healpix_surface: Dict[int, np.ndarray], config: Dict) -> tuple:
    """
    Pre-compute source densities AND coverage areas for each catalog in each pixel
    
    Returns:
        pixel_densities: Dict[pixel_id][cat_id] -> density (sources/steradian)
        pixel_coverage: Dict[pixel_id][cat_id] -> covered area (steradians)
    """
    pixel_densities = {}
    pixel_coverage = {}

    nside = config['healpix_nside']
    pixel_area_sr = 4 * np.pi / (12 * nside**2)

    print("Pre-computing pixel densities and coverage areas...")
    print("=" * 80)

    for pixel_id, sources_array in tqdm(healpix_surface.items(), desc="Computing densities & coverage"):
        pixel_densities[pixel_id] = {}
        pixel_coverage[pixel_id] = {}

        for cat_id in range(len(config['catalog_files'])):
            cat_mask = sources_array['catalog_id'] == cat_id
            cat_sources = sources_array[cat_mask]
            n_sources = len(cat_sources)

            if n_sources == 0:
                pixel_densities[pixel_id][cat_id] = 0.0
                pixel_coverage[pixel_id][cat_id] = 0.0
                continue

            # Local density = sources of this catalog in the pixel / pixel area
            # (Budavári & Szalay 2008: rho_i = N_i / Omega). Changed 2026-10-02: the
            # previous covered-area estimate (estimate_coverage_adaptive_subdivision)
            # overestimated the density by ~6e7 for a single source in a pixel (its
            # 3-sigma error circle was taken as the covered area) and by x2-2.5 for
            # 2-50 sources (occupied sub-pixel fraction ~ n/K for sparse points).
            # Tested against the observed chance-coincidence rate near other catalogs'
            # sources: n / pixel area is unbiased within ~5% (all cell sizes),
            # +-0.09 dex per catalog (analysis/referee_2026-09/density_estimator_test.py).
            coverage_sr = pixel_area_sr
            pixel_coverage[pixel_id][cat_id] = coverage_sr
            density = n_sources / pixel_area_sr

            pixel_densities[pixel_id][cat_id] = density

    print(f"✓ Computed densities and coverage for {len(pixel_densities)} pixels")
    print("=" * 80)
    print()

    return pixel_densities, pixel_coverage

def load_prior_completeness_table(config: Dict) -> None:
    """Load the per-catalog-set completeness table f_S (config 'prior_completeness_file').

    The table is written by src/estimate_prior_completeness.py (pipeline Stage 4.5)
    from a previous run, following the self-consistent prior of Budavári & Szalay
    (2008, Sect. V.3). Keys are catalog FILE NAMES joined by '|', so reordering the
    catalog list is safe. Sets not in the table use 'default_by_n' (pooled f of the
    rare sets with the same number of catalogs). Without a file, the scalar
    'prior_completeness' is used for every set. Stores the lookup in
    config['_prior_log_f_table'] / ['_prior_log_f_default'] (read by workers).
    """
    config['_prior_log_f_table'] = None
    path = config.get('prior_completeness_file')
    if not path:
        print(f"  Prior completeness: scalar f = {config.get('prior_completeness', 1.0)} for every catalog set")
        return
    if not os.path.exists(path):
        # Fail at startup: a silent fallback to the scalar f cost a full rerun
        # on 2026-09-29 (see NEW_CHANGES.md).
        raise FileNotFoundError(f"prior_completeness_file {path} not found")
    with open(path) as fh:
        t = json.load(fh)
    idx = {os.path.basename(p): i for i, p in enumerate(config['catalog_files'])}
    table, skipped = {}, 0
    for key, f in t['table'].items():
        ids = [idx.get(name) for name in key.split('|')]
        if None in ids:
            skipped += 1          # set involves a catalog not in this run
            continue
        table[frozenset(ids)] = float(np.log(f))
    default = {int(k): float(np.log(v)) for k, v in t['default_by_n'].items()}
    config['_prior_log_f_table'] = table
    config['_prior_log_f_default'] = default
    config['_prior_log_f_default_max'] = default[max(default)]
    print(f"  Prior completeness: table {path} ({len(table):,} catalog sets, {skipped} skipped, "
          f"created {t.get('created')}, converged={t.get('converged')}); "
          f"default f by n: " + ", ".join(f"{k}:{np.exp(v):.3f}" for k, v in sorted(default.items())[:6]))


def _log_prior_odds_core(densities: np.ndarray, log_completeness: float) -> float:
    """Pure-array prior math. See calculate_log_prior_odds for derivation."""
    log_rho = np.log(densities)
    return float(log_completeness + log_rho.min() - log_rho.sum())


def source_density(pixel_densities, pixel_id: int, cat_id: int) -> float:
    """Local density (sr^-1) of catalog `cat_id` in HEALPix pixel `pixel_id`.

    Callers pass the source's OWN pixel, where its catalog has >= 1 source, so the
    density is always > 0 in practice. The 1e-10 floor is only a guard against
    log(0) and must never set a result (2026-09-28: previously the GROUP pixel was
    used, and a boundary-buffer member whose catalog had no source there got
    exactly this floor, inflating its odds by >= 1e10 per such catalog).
    """
    if isinstance(pixel_densities, MmapPixelMap):
        rho = pixel_densities.get(pixel_id, cat_id, default=0.0) if pixel_densities.contains(pixel_id) else 0.0
    else:
        rho = pixel_densities.get(pixel_id, {}).get(cat_id, 0.0)
    return max(rho, 1e-10)


# ---------------- adaptive local density (density_estimator: split, 2026-11-29) ----------------
# rho_i is measured in a HEALPix cell that adapts to the distribution of catalog i: starting from
# the healpix_nside pixel of source i, the cell is replaced by its sub-pixel containing source i
# whenever the counts of catalog i in its 4 sub-pixels are inconsistent with a uniform density
# (p < density_split_p; exact multinomial test of the Pearson statistic, Radlow & Alf 1975, for
# parent counts <= _SPLIT_EXACT_NMAX, chi2 with 3 dof above). No split makes the cell side smaller
# than density_cap_factor x the catalog's median positional error. rho_i = count / cell area.
# Validated in analysis (shifted-position test): obs/pred of chance neighbours 1.01-1.04 inside
# footprints, vs 1.24 for the per-pixel estimator.
_SPLIT_EXACT_NMAX = 60
_SPLIT_MAX_ORDER = 16          # absolute limit (cell side 3.2"); the positional cap binds first


def _exact_multinomial_tables(nmax: int) -> Dict[int, Tuple[np.ndarray, np.ndarray]]:
    """For n = 1..nmax counts in 4 equiprobable cells: the Pearson statistic of every outcome
    in decreasing order and the cumulative probability P(X2 >= value) under uniformity."""
    tables = {}
    for n in range(1, nmax + 1):
        c = np.array([t for t in product(range(n + 1), repeat=3) if sum(t) <= n], dtype=np.int64)
        c = np.column_stack([c, n - c.sum(1)])
        logp = gammaln(n + 1) - gammaln(c + 1).sum(1) - n * np.log(4.0)
        x2 = ((c - n / 4.0) ** 2).sum(1) / (n / 4.0)
        o = np.argsort(-x2, kind='stable')
        tables[n] = (x2[o], np.cumsum(np.exp(logp[o])))
    return tables


def _split_pvalues(n: np.ndarray, x2: np.ndarray, tables: Dict) -> np.ndarray:
    """p-value of uniformity for parent counts n and Pearson statistics x2 (4 cells)."""
    p = np.ones(len(n))
    for v in np.unique(n):
        if 1 <= v <= _SPLIT_EXACT_NMAX:
            m = n == v
            xs, ps = tables[int(v)]
            k = np.searchsorted(-xs, -x2[m] + 1e-9, side='right') - 1   # last outcome with X2 >= x2
            p[m] = np.where(k >= 0, ps[np.clip(k, 0, None)], 0.0)
    big = n > _SPLIT_EXACT_NMAX
    p[big] = _chi2_dist.sf(x2[big], 3)
    return p


def compute_split_local_densities(catalogs: List[pd.DataFrame], config: Dict) -> Tuple[np.ndarray, np.ndarray]:
    """Per-source local density (sr^-1) by the split test (see block comment above).

    Returns (flat, offsets): rho of source (catalog c, source_id s) is flat[offsets[c] + s].
    Densities are computed on the de-duplicated catalogs, i.e. exactly the sources LyRA matches.
    """
    nside = int(config['healpix_nside'])
    l0 = int(round(np.log2(nside)))
    if 2 ** l0 != nside:
        raise ValueError("density_estimator 'split' needs healpix_nside to be a power of 2")
    lmax = _SPLIT_MAX_ORDER
    p_thr = float(config.get('density_split_p', 0.0027))
    cap_factor = float(config.get('density_cap_factor', 10.0))
    area = np.array([4 * np.pi / (12 * 4 ** L) for L in range(lmax + 1)])
    side_arcsec = np.degrees(np.sqrt(area)) * 3600.0
    hp = HEALPix(nside=2 ** lmax, order='nested', frame='icrs')
    tables = _exact_multinomial_tables(_SPLIT_EXACT_NMAX)
    n_cat = len(config['catalog_files'])
    sizes = np.zeros(n_cat, dtype=np.int64)
    per_cat = {}
    n_refined = n_total = 0
    for df in catalogs:
        if len(df) == 0:
            continue
        cat = int(df['catalog_id'].iloc[0])
        if not np.array_equal(df['source_id'].values, np.arange(len(df))):
            raise ValueError(f"catalog {cat}: source_id is not 0..n-1")
        pid = hp.lonlat_to_healpix(Longitude(df['ra'].values, unit=u.deg),
                                   Latitude(df['dec'].values, unit=u.deg)).astype(np.int64)
        allowed = np.flatnonzero(side_arcsec[:lmax + 1] >= cap_factor * float(np.median(df['pos_error'].values)))
        lcap = int(min(lmax, max(l0, allowed.max()))) if len(allowed) else l0
        counts = {L: np.unique(pid >> (2 * (lmax - L)), return_counts=True) for L in range(l0, lcap + 1)}

        def look(L, ids):
            u_, c_ = counts[L]
            j = np.clip(np.searchsorted(u_, ids), 0, len(u_) - 1)
            return np.where(u_[j] == ids, c_[j], 0)

        lev = np.full(len(pid), l0, dtype=np.int64)
        cnt = look(l0, pid >> (2 * (lmax - l0)))
        active = np.ones(len(pid), dtype=bool)
        for L in range(l0, lcap):
            idx = np.flatnonzero(active)
            if idx.size == 0:
                break
            cid = pid[idx] >> (2 * (lmax - L))
            ch = np.stack([look(L + 1, 4 * cid + k) for k in range(4)])
            e = cnt[idx] / 4.0
            x2 = ((ch - e) ** 2).sum(0) / e
            go = _split_pvalues(cnt[idx], x2, tables) < p_thr
            mv = idx[go]
            lev[mv] = L + 1
            cnt[mv] = look(L + 1, pid[mv] >> (2 * (lmax - L - 1)))
            active[idx[~go]] = False
        per_cat[cat] = cnt / area[lev]
        sizes[cat] = len(df)
        n_refined += int((lev > l0).sum())
        n_total += len(df)
    offsets = np.concatenate([[0], np.cumsum(sizes)]).astype(np.int64)
    flat = np.zeros(int(offsets[-1]), dtype=np.float64)
    for cat, rho in per_cat.items():
        flat[offsets[cat]:offsets[cat + 1]] = rho
    print(f"  Split-test local densities: {n_total:,} sources, refined below Nside {nside} "
          f"for {n_refined:,} ({n_refined / max(n_total, 1):.2%}); p < {p_thr}, cap {cap_factor:g} x median pos_error")
    return flat, offsets


def calculate_log_prior_odds(sources: List[Dict], config: Dict, pixel_densities: Dict,
                             group_arrays: Optional[Dict] = None,
                             indices: Optional[np.ndarray] = None) -> float:
    """
    Log prior odds of an n-way association (Budavári & Szalay 2008).

    For n sources from n catalogs with local densities rho_i, a random n-tuple is
    a true association with prior probability N*/prod(N_i) over any sky area A,
    where N* = rho* A is the number of true associations. Combined with the
    positional likelihood (B_pos / (4pi)^(n-1), per sr^(n-1)), the area cancels
    for every n:

        O = [B_pos / (4pi)^(n-1)] * B_phot * rho* / prod(rho_i)

    so neither the HEALPix pixel area nor the search volume enters the odds.
    rho* = f_S * min(rho_i): the density of true associations is at most that of
    the sparsest catalog, times the prior completeness f_S of this catalog set S
    (table from 'prior_completeness_file', see load_prior_completeness_table;
    otherwise the scalar 'prior_completeness', 1.0 = every source of the
    sparsest catalog has a counterpart). Each rho_i is the density of catalog i
    in the pixel where source i lies.

    Returns log(rho* / prod(rho_i))  [log sr^(n-1)].
    """
    n = indices.size if group_arrays is not None else len(sources)
    if group_arrays is not None:
        densities = group_arrays['density_per_source'][indices]
        cats = group_arrays['cat_id'][indices]
    else:
        if _local_density is not None:
            flat, offs = _local_density
            densities = np.array([flat[offs[int(s['catalog_id'])] + int(s['source_id'])]
                                  for s in sources], dtype=np.float64)
        else:
            densities = np.array([source_density(pixel_densities, int(s['pixel']), int(s['catalog_id']))
                                  for s in sources], dtype=np.float64)
        cats = [s['catalog_id'] for s in sources]
    if n < 2:
        return 0.0
    table = config.get('_prior_log_f_table')
    if table is not None:
        log_f = table.get(frozenset(int(c) for c in cats))
        if log_f is None:
            log_f = config['_prior_log_f_default'].get(n, config['_prior_log_f_default_max'])
    else:
        log_f = np.log(config.get('prior_completeness', 1.0))
    return _log_prior_odds_core(densities, log_f)



def _pineau_core(ras: np.ndarray, decs: np.ndarray,
                 sigmas_arcsec: np.ndarray, sigmas_rad: np.ndarray,
                 weights: np.ndarray, cos_dec: np.ndarray,
                 sin_ra_rad: np.ndarray, cos_ra_rad: np.ndarray) -> float:
    """Pure-array Pineau + Budavári math. See calculate_pineau_position_likelihood
    for derivation and references. Inputs must already be clipped/derived as in
    that function — this helper only does the chi-squared + determinant math.
    """
    n = ras.size
    sum_weights = weights.sum()
    if sum_weights <= 0:
        return 0.0

    cos2_dec = cos_dec * cos_dec
    ra_eff_weights = weights * cos2_dec
    sum_ra_eff = ra_eff_weights.sum()
    if sum_ra_eff <= 0:
        return 0.0

    sin_ra_sum = (ra_eff_weights * sin_ra_rad).sum()
    cos_ra_sum = (ra_eff_weights * cos_ra_rad).sum()
    ra_true = np.degrees(np.arctan2(sin_ra_sum, cos_ra_sum)) % 360.0
    dec_true = (weights * decs).sum() / sum_weights

    d_ra_deg = (ras - ra_true + 180.0) % 360.0 - 180.0
    delta_ra = d_ra_deg * cos_dec
    delta_dec = decs - dec_true

    delta_ra_arcsec = delta_ra * 3600.0
    delta_dec_arcsec = delta_dec * 3600.0
    delta_sq = delta_ra_arcsec * delta_ra_arcsec + delta_dec_arcsec * delta_dec_arcsec
    chi_squared = (delta_sq / (sigmas_arcsec * sigmas_arcsec)).sum()

    det_Sigma = 1.0 / (sum_weights * sum_weights)
    log_det_product = 4.0 * np.sum(np.log(sigmas_rad))

    log_det_ratio = 0.5 * (np.log(max(det_Sigma, 1e-300)) - log_det_product)
    log_exponential = -0.5 * chi_squared
    log_normalization = (n - 1) * np.log(2)
    log_B_pos = log_det_ratio + log_exponential + log_normalization

    B_pos = np.exp(np.clip(log_B_pos, -700, 700))
    if not np.isfinite(B_pos) or B_pos <= 0:
        return 0.0
    return B_pos


def calculate_pineau_position_likelihood(sources: List[Dict], config: Dict,
                                         group_arrays: Optional[Dict] = None,
                                         indices: Optional[np.ndarray] = None) -> float:
    """
    Calculate position Bayes factor using Pineau et al. (2017) chi-squared
    with Budavári & Szalay (2008) normalization.

    References:
        - Pineau et al. 2017, A&A, 597, A89, Equations 66-69 (chi-squared calculation)
        - Budavári & Szalay 2008, ApJ, 679, 301 (2^(n-1) normalization)
        - NWAY (Salvato et al. 2018) implementation

    Key features:
    - Estimates true source position as weighted mean (Pineau approach)
    - Measures chi-squared from estimated true position
    - Uses 2^(n-1) normalization to properly reward n-way matches (Budavári)
    - Naturally handles n-way matches with mixed precisions

    Formula (hybrid Pineau + Budavári):
        B_pos = [det(Σ) / ∏det(V_i)]^(1/2) × exp(-χ²/2) × 2^(n-1)

    For 2D isotropic covariance (RA, Dec with independent catalogs):
        det(Σ) = (∑w_i)^(-2)  where w_i = 1/σ_i²
        ∏det(V_i) = ∏σ_i^4
        χ² = ∑[(position_i - position_true)² / σ_i²]

    Returns:
        B_pos: Position Bayes factor in sr^-(n-1) units (float).
               Multiply by [Ω/(4π)]^(n-1) to get dimensionless B_n.
    """
    n = indices.size if group_arrays is not None else len(sources)
    if n < 2:
        return 0.0

    if group_arrays is not None:
        # Fast path: per-source quantities pre-computed at group entry.
        ras = group_arrays['ra'][indices]
        decs = group_arrays['dec'][indices]
        sigmas_arcsec = group_arrays['sigma_arcsec_pineau'][indices]
        sigmas_rad = group_arrays['sigma_rad_pineau'][indices]
        weights = group_arrays['weights_pineau'][indices]
        cos_dec = group_arrays['cos_dec'][indices]
        sin_ra_rad = group_arrays['sin_ra_rad'][indices]
        cos_ra_rad = group_arrays['cos_ra_rad'][indices]
    else:
        # Fallback: extract from dict-list. Bit-equivalent to the previous impl.
        ras = np.array([s['ra'] for s in sources])
        decs = np.array([s['dec'] for s in sources])
        sigmas_arcsec = np.clip(np.array([s['pos_error'] for s in sources]), 1e-10, 1e10)
        sigmas_rad = np.radians(sigmas_arcsec / 3600.0)
        weights = 1.0 / (sigmas_rad ** 2)
        ra_rad = np.radians(ras)
        cos_dec = np.cos(np.radians(decs))
        sin_ra_rad = np.sin(ra_rad)
        cos_ra_rad = np.cos(ra_rad)

    return _pineau_core(ras, decs, sigmas_arcsec, sigmas_rad, weights,
                        cos_dec, sin_ra_rad, cos_ra_rad)


def calculate_photometric_bayes_factor(sources: List[Dict], config: Dict,
                                       photometric_distributions: Dict = None,
                                       group_arrays: Optional[Dict] = None,
                                       indices: Optional[np.ndarray] = None) -> float:
    """Calculate photometric Bayes factor using pre-computed distributions"""

    if photometric_distributions is None:
        return 1.0  # No photometric information

    # Fast path: pre-computed per-source-pair log-LR matrix. Each pair's
    # contribution depends only on the two sources, not on the hypothesis,
    # so a single fancy-index sum replaces the O(n²) double Python loop +
    # extract_magnitude_pair / evaluate_histogram_probability per pair.
    if group_arrays is not None and group_arrays.get('log_lr_matrix') is not None and indices is not None:
        n = indices.size
        if n < 2:
            return 1.0
        i_pair, j_pair = np.triu_indices(n, k=1)
        gi = indices[i_pair]
        gj = indices[j_pair]
        total_log_lr = float(group_arrays['log_lr_matrix'][gi, gj].sum())
        return float(np.exp(total_log_lr))

    total_log_lr = 0.0
    N = len(sources)

    # For each pair of sources
    for i in range(N):
        for j in range(i + 1, N):
            src1, src2 = sources[i], sources[j]
            cat1_id, cat2_id = src1['catalog_id'], src2['catalog_id']

            # Get distribution key (smaller catalog_id first)
            pair_key = (min(cat1_id, cat2_id), max(cat1_id, cat2_id))

            if photometric_distributions and 'q' in photometric_distributions and pair_key in photometric_distributions['q']:
                # Extract magnitude measurements
                mag_measurements = extract_magnitude_pair(src1, src2, cat1_id, cat2_id, config)

                if mag_measurements:
                    # Get distributions
                    q_dist = photometric_distributions['q'][pair_key]
                    n_dist = photometric_distributions['n'][pair_key]

                    if q_dist is None or n_dist is None:
                        continue  # Skip this pair - no photometric distribution available

                    # Evaluate probabilities
                    q_prob = evaluate_histogram_probability(mag_measurements, q_dist)
                    n_prob = evaluate_histogram_probability(mag_measurements, n_dist)

                    if n_prob > 1e-20 and q_prob > 0:
                        lr = q_prob / max(n_prob, 1e-20)  # Prevent division by zero
                        # Clip lr to reasonable range before log
                        lr_clipped = np.clip(lr, 1e-10, 1e10)
                        total_log_lr += np.log(lr_clipped)
                    elif q_prob > 1e-20:
                        # If n_prob is zero but q_prob is nonzero, strong evidence for match
                        total_log_lr += 10.0  # Large positive log-likelihood

    return np.exp(total_log_lr)


def _max_sep_core(ras: np.ndarray, decs: np.ndarray) -> float:
    """Pure-array max-separation math (Vincenty, pairwise).

    Fully vectorized: builds upper-triangle pair indices once and calls
    angular_separation a single time on the broadcast pair arrays. Replaces
    the previous Python `for i in range(n-1)` loop that did n-1 separate
    angular_separation calls per hypothesis (n-1 dispatches × 100k hypotheses
    was ~M-scale dispatch overhead per dense group).
    """
    n = ras.size
    if n < 2:
        return 0.0
    i_idx, j_idx = np.triu_indices(n, k=1)
    seps = angular_separation(ras[i_idx], decs[i_idx], ras[j_idx], decs[j_idx])
    return float(np.max(seps))


def calculate_max_separation_streaming(sources: List[Dict],
                                       group_arrays: Optional[Dict] = None,
                                       indices: Optional[np.ndarray] = None) -> float:
    """Calculate max separation using angular_separation() Vincenty implementation"""
    n = indices.size if group_arrays is not None else len(sources)
    if n < 2:
        return 0.0

    if group_arrays is not None:
        ras = group_arrays['ra'][indices]
        decs = group_arrays['dec'][indices]
    else:
        ras = np.array([s['ra'] for s in sources], dtype=np.float64)
        decs = np.array([s['dec'] for s in sources], dtype=np.float64)

    return _max_sep_core(ras, decs)



def _set_pdeathsig():
    """Set PR_SET_PDEATHSIG so worker auto-terminates if parent dies (Linux only)."""
    if sys.platform == 'linux':
        try:
            import ctypes
            import signal
            ctypes.CDLL('libc.so.6').prctl(1, signal.SIGTERM)
        except Exception:
            pass


class MmapPixelMap:
    """Read-only (P, C) pixel map backed by mmap. Drop-in for nested-dict access:
        old:  pid in pmap                   → bool
        old:  pmap[pid].get(cid, default)   → float
        new:  pmap.contains(pid)            → bool
        new:  pmap.get(pid, cid, default)   → float

    All workers mmap the same file, so the kernel page cache stores ONE physical
    copy of the dense array regardless of worker count.
    """
    __slots__ = ('_arr', '_pid_to_row', '_C', '_mmap_handle', '_file_handle')

    def __init__(self, bin_path: str, meta_path: str):
        with open(meta_path) as f:
            meta = json.load(f)
        # JSON ints→str conversion — rebuild dict with int keys/values
        self._pid_to_row = {int(k): int(v) for k, v in meta['pixel_id_to_row'].items()}
        self._C = int(meta['shape'][1])
        self._file_handle = open(bin_path, 'rb')
        self._mmap_handle = mmap.mmap(
            self._file_handle.fileno(), 0, prot=mmap.PROT_READ,
        )
        self._arr = np.frombuffer(self._mmap_handle, dtype=meta['dtype']).reshape(meta['shape'])

    def contains(self, pixel_id: int) -> bool:
        return pixel_id in self._pid_to_row

    def get(self, pixel_id: int, cat_id: int, default: float = 0.0) -> float:
        row = self._pid_to_row.get(pixel_id)
        if row is None or not (0 <= cat_id < self._C):
            return default
        return float(self._arr[row, cat_id])

    def __bool__(self):
        return True  # we only build one when data exists


class MmapPhotometricDistributions:
    """Read-only photometric distribution store backed by mmap. Preserves the
    dict-of-dict-of-dict access pattern of the original:
        'q' in obj                          → bool
        obj['q']                            → {pair_key: {'hist':…, 'col1_bins':…, 'col2_bins':…}}
        pair_key in obj['q']                → bool
        obj['q'][pair_key]['hist']          → 2D np.ndarray view (mmap-backed)
    """
    __slots__ = ('_mmap_handle', '_file_handle', '_views', '_dtype')

    def __init__(self, bin_path: str, meta_path: str):
        self._file_handle = open(bin_path, 'rb')
        # Positions-only runs have no distributions, and mmap rejects an empty file
        self._mmap_handle = mmap.mmap(
            self._file_handle.fileno(), 0, prot=mmap.PROT_READ,
        ) if os.path.getsize(bin_path) else b''
        with open(meta_path) as f:
            meta = json.load(f)
        self._dtype = np.dtype(meta['dtype'])
        self._views = {'q': {}, 'n': {}}
        full_buf = np.frombuffer(self._mmap_handle, dtype=np.uint8)
        for p in meta['pairs']:
            kind = p['kind']
            key = (int(p['cat1']), int(p['cat2']))
            self._views[kind][key] = {
                'hist':      self._view(full_buf, p, 'hist'),
                'col1_bins': self._view(full_buf, p, 'col1_bins'),
                'col2_bins': self._view(full_buf, p, 'col2_bins'),
            }

    def _view(self, buf, p, field):
        off = int(p[f'{field}_offset'])
        shape = tuple(p[f'{field}_shape'])
        count = int(np.prod(shape))
        nbytes = count * self._dtype.itemsize
        return np.frombuffer(buf[off:off + nbytes], dtype=self._dtype).reshape(shape)

    def __contains__(self, kind):
        return kind in self._views

    def __getitem__(self, kind):
        return self._views[kind]

    def __bool__(self):
        return True


def _write_pixel_map_mmap(name: str, pixel_map: Dict[int, Dict[int, float]],
                          n_catalogs: int, out_dir: str) -> None:
    """Flatten {pixel_id: {cat_id: value}} into a dense (P, C) float64 array.

    Writes two files in out_dir:
        <name>.bin         raw float64 bytes
        <name>.meta.json   {dtype, shape, pixel_id_to_row}
    """
    pixel_ids = sorted(pixel_map.keys())
    P, C = len(pixel_ids), n_catalogs
    arr = np.zeros((P, C), dtype=np.float64)
    for row, pid in enumerate(pixel_ids):
        inner = pixel_map[pid]
        for cid, val in inner.items():
            if 0 <= cid < C:
                arr[row, cid] = val
    bin_path = os.path.join(out_dir, f'{name}.bin')
    meta_path = os.path.join(out_dir, f'{name}.meta.json')
    arr.tofile(bin_path)
    meta = {
        'dtype': 'float64',
        'shape': [P, C],
        'pixel_id_to_row': {str(int(p)): int(i) for i, p in enumerate(pixel_ids)},
    }
    with open(meta_path, 'w') as f:
        json.dump(meta, f)


def _write_photometric_mmap(photometric_distributions: Dict, out_dir: str) -> None:
    """Flatten photometric_distributions (dict-of-dict-of-arrays) into one binary blob
    plus a JSON offset map. Each pair×kind contributes three contiguous float64 arrays
    (hist, col1_bins, col2_bins); n_samples metadata is discarded (not used in matching).

    Writes two files in out_dir:
        photometric_dist.bin         concatenated float64 bytes
        photometric_dist.meta.json   {dtype, pairs: [{kind, cat1, cat2, *_offset, *_shape}]}
    """
    bin_path = os.path.join(out_dir, 'photometric_dist.bin')
    meta_path = os.path.join(out_dir, 'photometric_dist.meta.json')
    pairs_meta = []
    offset = 0
    dtype = np.float64
    itemsize = np.dtype(dtype).itemsize

    with open(bin_path, 'wb') as fout:
        for kind in ('q', 'n'):
            kind_dict = photometric_distributions.get(kind, {})
            for pair_key, dist in kind_dict.items():
                if dist is None:
                    continue
                hist = np.ascontiguousarray(dist['hist'], dtype=dtype)
                c1 = np.ascontiguousarray(dist['col1_bins'], dtype=dtype)
                c2 = np.ascontiguousarray(dist['col2_bins'], dtype=dtype)
                entry = {
                    'kind': kind,
                    'cat1': int(pair_key[0]),
                    'cat2': int(pair_key[1]),
                    'hist_offset': offset,
                    'hist_shape': list(hist.shape),
                }
                fout.write(hist.tobytes())
                offset += hist.nbytes
                entry['col1_bins_offset'] = offset
                entry['col1_bins_shape'] = list(c1.shape)
                fout.write(c1.tobytes())
                offset += c1.nbytes
                entry['col2_bins_offset'] = offset
                entry['col2_bins_shape'] = list(c2.shape)
                fout.write(c2.tobytes())
                offset += c2.nbytes
                pairs_meta.append(entry)

    meta = {'dtype': 'float64', 'pairs': pairs_meta}
    with open(meta_path, 'w') as f:
        json.dump(meta, f)


def _init_bayesian_worker(config, shared_data_dir):
    """Worker initializer: mmap shared read-only data from disk (zero-copy — one
    kernel-page-cache copy across ALL workers, not one private copy per worker)."""
    global _bayesian_worker_config, _bayesian_worker_photometric_distributions
    global _bayesian_worker_pixel_densities, _bayesian_worker_pixel_coverage, _local_density
    _bayesian_worker_config = config
    ld_path = os.path.join(shared_data_dir, 'local_density_flat.npy')
    if os.path.exists(ld_path):
        _local_density = (np.load(ld_path, mmap_mode='r'),
                          np.load(os.path.join(shared_data_dir, 'local_density_offsets.npy')))
    else:
        _local_density = None
    _bayesian_worker_pixel_densities = MmapPixelMap(
        os.path.join(shared_data_dir, 'pixel_densities.bin'),
        os.path.join(shared_data_dir, 'pixel_densities.meta.json'),
    )
    _bayesian_worker_pixel_coverage = MmapPixelMap(
        os.path.join(shared_data_dir, 'pixel_coverage.bin'),
        os.path.join(shared_data_dir, 'pixel_coverage.meta.json'),
    )
    _bayesian_worker_photometric_distributions = MmapPhotometricDistributions(
        os.path.join(shared_data_dir, 'photometric_dist.bin'),
        os.path.join(shared_data_dir, 'photometric_dist.meta.json'),
    )
    _set_pdeathsig()


def process_single_spatial_group(args):
    """Process single spatial group - for parallel execution"""
    try:
        group_id, group = args
        config = _bayesian_worker_config
        photometric_distributions = _bayesian_worker_photometric_distributions
        pixel_densities = _bayesian_worker_pixel_densities
        pixel_coverage = _bayesian_worker_pixel_coverage

        # Handle enhanced groups with pre-computed separation matrix
        if isinstance(group, dict) and 'sources' in group:
            sources = group['sources']
        else:
            sources = group

        if len(sources) < 2:
            return None

        pixel_id = sources[0].get('pixel', None) if sources else None

        group_results, null_posterior, n_floored = calculate_budavari_posteriors_streaming(
            sources, config, pixel_id,
            photometric_distributions, pixel_densities, pixel_coverage
        )

        # Add group metadata
        for result in group_results:
            result['group_id'] = group_id
            result['group_size'] = len(sources)

        # IPC slim: replace each hypothesis's `sources` list-of-dicts with a slim
        # `_encoded_source_ids` list of int64 (cat_id * ENCODE_SHIFT + src_id).
        # The parent reconstructs full source dicts from its in-memory copy of
        # the input group. Without this, every group return pickles ~MB-scale
        # nested dicts (full source records repeated across 100k+ hypotheses);
        # with it, the per-group return drops to a few hundred KB.
        for result in group_results:
            result['_encoded_source_ids'] = [
                int(s['catalog_id']) * ENCODE_SHIFT + int(s['source_id'])
                for s in result['sources']
            ]
            del result['sources']

        return (group_results, null_posterior, n_floored)

    except Exception as e:
      print(f"\nERROR in group {group_id} ({len(sources) if 'sources' in locals() else '?'} sources):\n{traceback.format_exc()}")
      return None


def generate_all_match_hypotheses(sources: List[Dict], config: Dict) -> List[Dict]:
    """
    Generate match hypotheses using fully symmetric adaptive approach.
    
    STRATEGY 1: Small groups (≤15 sources) → Exhaustive (complete, symmetric)
    STRATEGY 2: Large groups (>15 sources) → Symmetric K-NN with deduplication
    
    Key Features:
    - FULLY SYMMETRIC: All catalogs treated equally (every catalog gets anchor turn)
    - ARBITRARY N-WAY: Works for 2, 3, 4, ..., k-way matches
    - DYNAMIC THRESHOLD: Adapts automatically to each group
    - EFFICIENT DEDUPLICATION: Prevents redundant hypotheses
    """
    # Group sources by catalog
    catalog_sources = defaultdict(list)
    for source in sources:
        catalog_sources[source['catalog_id']].append(source)

    catalog_ids = list(catalog_sources.keys())

    if len(catalog_ids) < 2:
        return []

    n_sources = len(sources)
    exhaustive_threshold = config.get('hypothesis_exhaustive_threshold', 20)

    # STRATEGY 1: Exhaustive (small groups - always symmetric)
    if n_sources <= exhaustive_threshold:
        return generate_hypotheses_exhaustive(catalog_sources, catalog_ids, config.get('max_hypotheses_per_group', 100000))

    # STRATEGY 2: Symmetric K-NN (large groups)
    else:
        return generate_hypotheses_symmetric_knn(
            sources, catalog_sources, catalog_ids, config
        )


def generate_hypotheses_exhaustive(catalog_sources: Dict, catalog_ids: List[int], max_hypotheses: int = 100000) -> List[Dict]:
    """
    Exhaustive hypothesis generation - fully symmetric by definition.
    Generates ALL possible n-way cross-catalog matches, up to max_hypotheses.
    """
    all_hypotheses = []

    # For each possible number of catalogs (2-way, 3-way, ..., n-way)
    for n_cats in range(2, len(catalog_ids) + 1):
        # For each catalog combination
        for catalog_subset in combinations(catalog_ids, n_cats):
            # Get source lists for chosen catalogs
            catalog_source_lists = [catalog_sources[cat_id] for cat_id in catalog_subset]

            # Generate all source combinations (Cartesian product)
            for combo in product(*catalog_source_lists):
                hypothesis = {
                    'sources': list(combo),
                    'catalog_ids': list(catalog_subset),
                    'n_catalogs': len(catalog_subset),
                    'log_B_pos': -np.inf,
                }
                all_hypotheses.append(hypothesis)
                if len(all_hypotheses) >= max_hypotheses:
                    return all_hypotheses

    return all_hypotheses


# ═══════════════════════════════════════════════════════════════════════════
# SMART CATALOG SELECTION HELPER FUNCTIONS (Section 25)
# ═══════════════════════════════════════════════════════════════════════════

# Catalogs for which we've already emitted the pos_error-fallback warning.
_POS_ERROR_FALLBACK_WARNED: set = set()


def _calculate_log_B_pos_arrays(ras: np.ndarray,
                                decs: np.ndarray,
                                sigmas_arcsec: np.ndarray) -> float:
    """
    Core log-space B_pos computation on pre-extracted numpy arrays.

    Same formula as `calculate_log_B_pos` but bypasses the per-call dict →
    array conversion — used by the smart-selection hot path where arrays can
    be indexed/sliced cheaply across many candidate evaluations.

    Assumes the caller has already validated sigmas (no NaN, no ≤0). Clips
    sigmas to [1e-10, 1e10] arcsec defensively.
    """
    n = len(ras)
    if n < 2:
        return 0.0

    sigmas_arcsec = np.clip(sigmas_arcsec, 1e-10, 1e10)
    sigmas_rad = np.radians(sigmas_arcsec / 3600.0)
    weights = 1.0 / (sigmas_rad ** 2)
    sum_weights = float(np.sum(weights))

    if sum_weights <= 0:
        return -np.inf

    cos_dec = np.cos(np.radians(decs))
    ra_eff_weights = weights * (cos_dec ** 2)
    sum_ra_eff = float(np.sum(ra_eff_weights))

    if sum_ra_eff <= 0:
        return -np.inf

    sin_ra_sum = float(np.sum(ra_eff_weights * np.sin(np.radians(ras))))
    cos_ra_sum = float(np.sum(ra_eff_weights * np.cos(np.radians(ras))))
    ra_mean = np.degrees(np.arctan2(sin_ra_sum, cos_ra_sum)) % 360.0
    dec_mean = float(np.sum(weights * decs) / sum_weights)

    # RA wraparound-safe difference + per-source cos(dec) metric
    d_ra_deg = (ras - ra_mean + 180.0) % 360.0 - 180.0
    d_ra = d_ra_deg * cos_dec * 3600.0  # arcsec
    d_dec = (decs - dec_mean) * 3600.0  # arcsec
    chi_squared = float(np.sum((d_ra ** 2 + d_dec ** 2) / (sigmas_arcsec ** 2)))

    # Log determinants in radians — prefactor √[det(Σ)/∏det(V_i)]
    log_det_Sigma = -2.0 * np.log(sum_weights)
    log_det_product = 4.0 * float(np.sum(np.log(sigmas_rad)))

    return (
        0.5 * (log_det_Sigma - log_det_product)  # w_0/w_n prefactor (tight-σ reward)
        - 0.5 * chi_squared                       # likelihood
        + (n - 1) * np.log(2.0)                   # Budavári multiplicity
    )


def calculate_log_B_pos(sources: List[Dict]) -> float:
    """
    Log-space B_pos using the full Pineau + Budavári formula with the
    w_0/w_n prefactor (2026-04-20 rewrite).

    Returns log(B_pos) where B_pos is in sr^-(n-1) units:
        B_pos = √[det(Σ) / ∏det(V_i)] × exp(-χ²/2) × 2^(n-1)

    For 2D isotropic covariance:
        det(Σ) = (Σw_i)^(-2),  ∏det(V_i) = ∏σ_i^4  (all in radians)

    Log-space arithmetic keeps the value finite even for 100+ tight-σ sources
    where the linear B_pos would overflow float64.

    Returns:
        0.0 (log 1) when n < 2 — a single source has no positional constraint.
        -inf when weights degenerate to zero (all σ huge, or all sources at a pole).

    Missing / non-finite / non-positive `pos_error` falls back to 1.0 arcsec
    and logs a one-time warning per catalog.

    References:
        - Pineau et al. 2017, A&A, 597, A89 (χ² from weighted mean)
        - Budavári & Szalay 2008, ApJ, 679, 301 (2^(n-1) multiplicity + prefactor)
    """
    n = len(sources)
    if n < 2:
        return 0.0

    ras = np.array([s['ra'] for s in sources], dtype=np.float64)
    decs = np.array([s['dec'] for s in sources], dtype=np.float64)
    sigmas_raw = np.array([s.get('pos_error', np.nan) for s in sources], dtype=np.float64)

    bad = ~np.isfinite(sigmas_raw) | (sigmas_raw <= 0)
    if np.any(bad):
        for src_idx in np.where(bad)[0]:
            cat_id = sources[int(src_idx)].get('catalog_id')
            if cat_id is not None and cat_id not in _POS_ERROR_FALLBACK_WARNED:
                _POS_ERROR_FALLBACK_WARNED.add(cat_id)
                print(f"  [warning] catalog_id={cat_id}: missing/invalid pos_error — falling back to 1.0 arcsec")
        sigmas_arcsec = np.where(bad, 1.0, sigmas_raw)
    else:
        sigmas_arcsec = sigmas_raw

    return _calculate_log_B_pos_arrays(ras, decs, sigmas_arcsec)


# ═══════════════════════════════════════════════════════════════════════════
# ORIGINAL K-NN FUNCTION (renamed for wrapper pattern)
# ═══════════════════════════════════════════════════════════════════════════

def _estimate_B_pos_fast_cached(hypothesis_sources: List[Dict]) -> float:
    """
    Linear-space B_pos for hypothesis ranking in the K-NN path. Thin wrapper
    around `calculate_log_B_pos` that converts back to linear space.

    Overflow is rare in the K-NN path (≤6 catalogs, by smart_catalog_selection
    _threshold), but n-way tight-σ cases can still exceed float64 exp range.
    We return +inf on overflow rather than silently clipping to exp(700); the
    ranking downstream uses max/sort/percentile comparisons that are still
    well-defined with +inf entries.
    """
    if len(hypothesis_sources) < 2:
        return 0.0

    log_B = calculate_log_B_pos(hypothesis_sources)
    if not np.isfinite(log_B):
        return 0.0 if log_B < 0 else float('inf')
    if log_B > 700.0:
        return float('inf')
    if log_B < -700.0:
        return 0.0
    return float(np.exp(log_B))


def _generate_hypotheses_all_catalogs(sources: List[Dict],
                                      catalog_sources: Dict,
                                      catalog_ids: List[int],
                                      config: Dict) -> List[Dict]:
    """
    Optimized K-NN hypothesis generation with full symmetry.

    Optimizations vs. original:
    1. Pre-compute Cartesian coordinates per catalog (not per-source)
    2. Batch KD-tree queries: query all anchors in one call per catalog pair
    3. Cache per-pair chord distance limits (computed once, not per-query)
    """
    max_hypotheses = config.get('max_hypotheses_per_group', 100000)
    absolute_min = config.get('min_bayes_factor_threshold', 1e-6)
    k_neighbors = config.get('knn_k', 10)

    if 'random_seed' in config:
        random.seed(config['random_seed'])
        np.random.seed(config['random_seed'])

    # ═══════════════════════════════════════════════════════════════
    # PRE-COMPUTATION: Cartesian coordinates and KD-trees per catalog
    # ═══════════════════════════════════════════════════════════════
    catalog_trees = {}
    catalog_source_lists = {}
    catalog_cartesian = {}

    for cat_id in catalog_ids:
        cat_sources = catalog_sources[cat_id]
        if cat_sources:
            cat_coords = build_cartesian_coords(cat_sources)
            catalog_trees[cat_id] = cKDTree(cat_coords)
            catalog_source_lists[cat_id] = cat_sources
            catalog_cartesian[cat_id] = cat_coords

    # ═══════════════════════════════════════════════════════════════
    # PRE-COMPUTATION: Per-pair chord distance limits
    # r_AB = multiplier * sqrt(sigma_A^2 + sigma_B^2)
    # ═══════════════════════════════════════════════════════════════
    angular_resolutions = config.get('angular_resolutions')
    multiplier = config.get('search_radius_multiplier', 3.0)
    pair_chord_limits = {}
    for cat_a in catalog_ids:
        for cat_b in catalog_ids:
            if cat_a != cat_b:
                r = multiplier * math.sqrt(angular_resolutions[cat_a]**2 + angular_resolutions[cat_b]**2)
                pair_chord_limits[(cat_a, cat_b)] = angular_to_chord_distance(r)

    # ═══════════════════════════════════════════════════════════════
    # PRE-COMPUTATION: Batch KD-tree queries
    # For each catalog pair (anchor_cat, other_cat), query ALL anchor
    # sources at once. Result: knn_cache[(anchor_cat, other_cat)] =
    # dict mapping anchor index -> list of matched source dicts
    # ═══════════════════════════════════════════════════════════════
    knn_cache = {}

    for anchor_cat in catalog_ids:
        if anchor_cat not in catalog_cartesian:
            continue
        anchor_coords = catalog_cartesian[anchor_cat]
        n_anchor = len(anchor_coords)

        for other_cat in catalog_ids:
            if other_cat == anchor_cat:
                continue
            if other_cat not in catalog_trees:
                knn_cache[(anchor_cat, other_cat)] = {}
                continue

            tree = catalog_trees[other_cat]
            other_sources = catalog_source_lists[other_cat]
            n_other = len(other_sources)
            k_query = min(k_neighbors, n_other)

            if k_query == 0:
                knn_cache[(anchor_cat, other_cat)] = {}
                continue

            # BATCH QUERY: All anchor sources at once (single C call)
            distances, indices = tree.query(anchor_coords, k=k_query)

            # Ensure 2D shape even if k_query == 1
            if distances.ndim == 1:
                distances = distances[:, np.newaxis]
                indices = indices[:, np.newaxis]

            # Per-pair chord limit for this catalog pair
            chord_limit = pair_chord_limits[(anchor_cat, other_cat)]

            # Build per-anchor matched source lists
            pair_cache = {}
            for anchor_idx in range(n_anchor):
                dists = distances[anchor_idx]
                idxs = indices[anchor_idx]

                valid_mask = dists <= chord_limit
                valid_indices = idxs[valid_mask]

                matched = []
                for vi in valid_indices:
                    vi_int = int(vi)
                    if 0 <= vi_int < n_other:
                        matched.append(other_sources[vi_int])

                if matched:
                    pair_cache[anchor_idx] = matched

            knn_cache[(anchor_cat, other_cat)] = pair_cache

    # ═══════════════════════════════════════════════════════════════
    # PASS 1: SAMPLE TO ESTIMATE DISTRIBUTION
    # ═══════════════════════════════════════════════════════════════
    n_sample = min(1000, max_hypotheses // 10)
    sample_B_pos = []
    for _ in range(n_sample):
        n_cats = random.randint(2, len(catalog_ids))
        selected_cats = random.sample(catalog_ids, n_cats)

        try:
            selected_sources = [random.choice(catalog_sources[cat]) for cat in selected_cats]
            B_pos_est = _estimate_B_pos_fast_cached(selected_sources)
            sample_B_pos.append(B_pos_est)
        except (IndexError, ValueError):
            continue

    if len(sample_B_pos) < 10:
        return generate_hypotheses_exhaustive(catalog_sources, catalog_ids, max_hypotheses)

    # ═══════════════════════════════════════════════════════════════
    # PASS 2: CALCULATE DYNAMIC THRESHOLD
    # ═══════════════════════════════════════════════════════════════
    sample_B_pos.sort(reverse=True)
    percentile = config.get('hypothesis_quality_percentile', 10)
    percentile_idx = int(len(sample_B_pos) * percentile / 100)
    dynamic_threshold = sample_B_pos[percentile_idx]
    dynamic_threshold = max(dynamic_threshold, absolute_min)

    # ═══════════════════════════════════════════════════════════════
    # PASS 3: SYMMETRIC GENERATION FROM ALL ANCHOR DIRECTIONS
    # Uses pre-computed KNN cache (no per-source tree queries)
    # ═══════════════════════════════════════════════════════════════
    unique_hypotheses = {}

    for n_cats in range(2, len(catalog_ids) + 1):
        for catalog_subset in combinations(catalog_ids, n_cats):
            for anchor_cat in catalog_subset:
                other_cats = [cat for cat in catalog_subset if cat != anchor_cat]

                if anchor_cat not in catalog_source_lists:
                    continue

                anchor_sources = catalog_source_lists[anchor_cat]

                for anchor_idx, anchor_source in enumerate(anchor_sources):
                    # Look up pre-computed KNN results (O(1) dict lookup)
                    catalog_matches = {}
                    skip = False
                    for other_cat in other_cats:
                        pair_cache = knn_cache.get((anchor_cat, other_cat), {})
                        matched = pair_cache.get(anchor_idx, [])
                        if not matched:
                            skip = True
                            break
                        catalog_matches[other_cat] = matched

                    if skip:
                        continue

                    match_lists = [catalog_matches[cat] for cat in other_cats]

                    for combo in product(*match_lists):
                        hypothesis_sources = [anchor_source] + list(combo)

                        source_keys = frozenset([
                            (s['catalog_id'], s['source_id']) for s in hypothesis_sources
                        ])

                        if source_keys in unique_hypotheses:
                            continue

                        B_pos_est = _estimate_B_pos_fast_cached(hypothesis_sources)

                        if B_pos_est >= dynamic_threshold:
                            unique_hypotheses[source_keys] = {
                                'sources': hypothesis_sources,
                                'catalog_ids': sorted([s['catalog_id'] for s in hypothesis_sources]),
                                'n_catalogs': n_cats,
                                'B_pos_estimate': B_pos_est
                            }

    # ═══════════════════════════════════════════════════════════════
    # POST-PROCESSING: Return Top-K by Quality
    # ═══════════════════════════════════════════════════════════════
    all_hypotheses_with_quality = list(unique_hypotheses.values())

    if len(all_hypotheses_with_quality) > max_hypotheses:
        print(f"  Group generated {len(all_hypotheses_with_quality)} hypotheses, selecting top {max_hypotheses} by quality")
        all_hypotheses_with_quality.sort(
            key=lambda h: h['B_pos_estimate'],
            reverse=True
        )
        all_hypotheses_with_quality = all_hypotheses_with_quality[:max_hypotheses]

    final_hypotheses = []
    for hyp_dict in all_hypotheses_with_quality:
        final_hypotheses.append({
            'sources': hyp_dict['sources'],
            'catalog_ids': hyp_dict['catalog_ids'],
            'n_catalogs': hyp_dict['n_catalogs'],
            'log_B_pos': -np.inf,
        })

    return final_hypotheses


# ═══════════════════════════════════════════════════════════════════════════
# SMART CATALOG SELECTION - HIERARCHICAL MATCHING (Section 25)
# ═══════════════════════════════════════════════════════════════════════════

def generate_hypotheses_smart_selection(sources: List[Dict],
                                        catalog_sources: Dict,
                                        catalog_ids: List[int],
                                        config: Dict) -> List[Dict]:
    """
    Smart catalog selection for 100+ catalogs — structural rewrite 2026-04-20.

    Per-anchor pipeline:
      Phase 1 (harvest): for each other catalog, keep top-k nearest sources
                          within the per-pair search radius.
      Phase 2 (greedy):  forward-grow the hypothesis by picking the candidate
                          that maximises log(B_pos) at each step. Accept only
                          if the joint log_B_pos strictly increases. Terminates
                          naturally when no addition helps — the cap is only a
                          safety ceiling. Catalog uniqueness enforced.
      Phase 3 (swap):    local-search refinement — try replacing each member
                          with any unused candidate; accept swaps that raise
                          the joint log_B_pos. Iterate until convergence or
                          max swap iterations.
      Phase 4 (dedup):   frozenset of (catalog_id, source_id) deduplicates
                          hypotheses across the anchor loop.

    Replaces the older greedy pipeline that used a broken approximation
    (missing the w_0/w_n prefactor) plus an arbitrary 1.1× improvement gate,
    which systematically rejected tight-σ (Gaia-precision) matches and was
    path-dependent in the order of acceptance.
    """
    max_n_way = int(config.get('max_n_way_match', 100))
    max_hypotheses = config.get('max_hypotheses_per_group', 100000)
    candidates_per_catalog = int(config.get('candidates_per_catalog', 3))
    max_swap_iters = int(config.get('hypothesis_swap_max_iterations', 5))

    n_sources = len(sources)
    n_catalogs = len(catalog_ids)

    if n_sources == 0 or n_catalogs < 2:
        return []

    # Small groups: exhaustive is already complete and symmetric
    if n_sources <= config.get('hypothesis_exhaustive_threshold', 20):
        return generate_hypotheses_exhaustive(catalog_sources, catalog_ids, max_hypotheses)

    # Build KD-trees + cache Cartesian coords once per catalog
    catalog_trees = {}
    catalog_source_lists = {}
    catalog_cartesian = {}
    for cat_id in catalog_ids:
        cat_sources = catalog_sources.get(cat_id, [])
        if not cat_sources:
            continue
        try:
            coords = build_cartesian_coords(cat_sources)
            catalog_trees[cat_id] = cKDTree(coords)
            catalog_source_lists[cat_id] = cat_sources
            catalog_cartesian[cat_id] = coords
        except (ValueError, TypeError) as e:
            print(f"  [warning] skipping catalog_id={cat_id} (KD-tree build failed: {e})")
            continue

    valid_catalog_ids = list(catalog_trees.keys())
    if len(valid_catalog_ids) < 2:
        return []

    # Safe dict-based angular_resolutions lookup — protects against
    # non-contiguous catalog IDs silently falling back to 1.0 arcsec.
    angular_resolutions_list = config.get('angular_resolutions') or []
    resolutions_by_cat = {i: float(r) for i, r in enumerate(angular_resolutions_list)}
    multiplier = config.get('search_radius_multiplier', 3.0)

    unique_hypotheses = {}

    for anchor_cat in valid_catalog_ids:
        anchor_sources = catalog_source_lists[anchor_cat]
        anchor_coords_arr = catalog_cartesian[anchor_cat]

        for anchor_pos, anchor_source in enumerate(anchor_sources):
            # Pre-cached Cartesian coord for this anchor (no per-call rebuild)
            anchor_coord = anchor_coords_arr[anchor_pos]
            anchor_sigma = anchor_source.get('pos_error', 1.0)
            if not np.isfinite(anchor_sigma) or anchor_sigma <= 0:
                anchor_sigma = 1.0

            # ─────────────────────────────────────────────────────────
            # PHASE 1: Harvest top-k candidates per other catalog
            # ─────────────────────────────────────────────────────────
            candidates_by_cat = {}
            for other_cat in valid_catalog_ids:
                if other_cat == anchor_cat:
                    continue

                tree = catalog_trees[other_cat]
                sources_list = catalog_source_lists[other_cat]
                if not sources_list or tree is None:
                    continue

                k_query = min(candidates_per_catalog, len(sources_list))
                if k_query == 0:
                    continue

                sigma_other = resolutions_by_cat.get(other_cat, 1.0)
                pair_radius = multiplier * math.sqrt(anchor_sigma ** 2 + sigma_other ** 2)
                pair_chord = angular_to_chord_distance(pair_radius)

                distances, indices = tree.query(anchor_coord, k=k_query)
                distances = np.atleast_1d(distances)
                indices = np.atleast_1d(indices)

                valid_mask = distances <= pair_chord
                if not np.any(valid_mask):
                    continue

                matched = []
                for i in indices[valid_mask]:
                    idx = int(i)
                    if 0 <= idx < len(sources_list):
                        matched.append(sources_list[idx])

                if matched:
                    candidates_by_cat[other_cat] = matched

            if not candidates_by_cat:
                continue

            # ─────────────────────────────────────────────────────────
            # FLATTEN candidates + anchor into numpy arrays for the hot
            # path. Phase 2/3 index into these arrays (cheap) instead of
            # rebuilding arrays from dict lists on every evaluation.
            # Index 0 is the anchor; remaining indices group by catalog.
            # ─────────────────────────────────────────────────────────
            n_cands = sum(len(cl) for cl in candidates_by_cat.values())
            n_total = 1 + n_cands
            arr_ras = np.empty(n_total, dtype=np.float64)
            arr_decs = np.empty(n_total, dtype=np.float64)
            arr_sigmas = np.empty(n_total, dtype=np.float64)
            arr_cats = np.empty(n_total, dtype=np.int64)
            arr_sources = [None] * n_total
            arr_keys = [None] * n_total

            arr_ras[0] = anchor_source['ra']
            arr_decs[0] = anchor_source['dec']
            arr_sigmas[0] = anchor_source.get('pos_error', np.nan)
            arr_cats[0] = int(anchor_source['catalog_id'])
            arr_sources[0] = anchor_source
            arr_keys[0] = (int(anchor_source['catalog_id']), anchor_source['source_id'])

            cand_indices_by_cat = {}
            next_idx = 1
            for cat_id, cand_list in candidates_by_cat.items():
                cat_indices = []
                for cand in cand_list:
                    arr_ras[next_idx] = cand['ra']
                    arr_decs[next_idx] = cand['dec']
                    arr_sigmas[next_idx] = cand.get('pos_error', np.nan)
                    arr_cats[next_idx] = int(cand['catalog_id'])
                    arr_sources[next_idx] = cand
                    arr_keys[next_idx] = (int(cand['catalog_id']), cand['source_id'])
                    cat_indices.append(next_idx)
                    next_idx += 1
                cand_indices_by_cat[int(cat_id)] = cat_indices

            # Sanitize sigmas once (warn-once per catalog on fallback)
            bad_sigma = ~np.isfinite(arr_sigmas) | (arr_sigmas <= 0)
            if np.any(bad_sigma):
                for bi in np.where(bad_sigma)[0]:
                    ck = int(arr_cats[bi])
                    if ck not in _POS_ERROR_FALLBACK_WARNED:
                        _POS_ERROR_FALLBACK_WARNED.add(ck)
                        print(f"  [warning] catalog_id={ck}: missing/invalid pos_error — falling back to 1.0 arcsec")
                arr_sigmas = np.where(bad_sigma, 1.0, arr_sigmas)

            # ─────────────────────────────────────────────────────────
            # PHASE 2: Forward-greedy by log(B_pos) delta
            # Accept strictly positive delta (trial > current). The cap
            # is a safety ceiling — delta will naturally go negative for
            # inconsistent additions and stop the loop.
            #
            # Ranking is on log(B_pos) alone rather than log(B_pos × B_phot / λ):
            # λ and Ω are anchor-group constants across candidates, so ranking
            # by B_pos is equivalent up to a constant factor. Photometry is
            # weak or missing for most candidates and is re-scored by the full
            # tournament in calculate_budavari_posteriors_streaming, which sees
            # the complete odds. This keeps the hot path free of pixel_id
            # plumbing and density-dict lookups.
            # ─────────────────────────────────────────────────────────
            current_idx = [0]  # anchor at array index 0
            current_log_B = 0.0  # log(1) for single source
            used_cats = {int(arr_cats[0])}
            used_source_keys = {arr_keys[0]}

            while len(current_idx) < max_n_way:
                best_i = -1
                best_trial_log_B = current_log_B

                for cat_id, cand_indices in cand_indices_by_cat.items():
                    if cat_id in used_cats:
                        continue
                    for i in cand_indices:
                        trial = np.array(current_idx + [i], dtype=np.int64)
                        trial_log_B = _calculate_log_B_pos_arrays(
                            arr_ras[trial], arr_decs[trial], arr_sigmas[trial]
                        )
                        if trial_log_B > best_trial_log_B:
                            best_trial_log_B = trial_log_B
                            best_i = i

                if best_i < 0:
                    break

                current_idx.append(best_i)
                current_log_B = best_trial_log_B
                used_cats.add(int(arr_cats[best_i]))
                used_source_keys.add(arr_keys[best_i])

                # Emit each forward-greedy prefix as its own hypothesis. Tight
                # sub-clusters (e.g. 4 sources at <0.005" separation) are walked
                # through as intermediate states then absorbed into looser
                # terminal bundles; without this emission they only appear inside
                # a superset hypothesis and are orphaned when the superset loses
                # greedy on a shared source. Frozenset dedup with max-log_B_pos
                # tie-break: same prefix reachable from multiple anchors keeps
                # the highest evaluated log(B_pos).
                if config.get('emit_intermediate_hypotheses', True) and len(current_idx) >= 2:
                    prefix_key = frozenset(arr_keys[j] for j in current_idx)
                    existing = unique_hypotheses.get(prefix_key)
                    if existing is None or current_log_B > existing['log_B_pos']:
                        unique_hypotheses[prefix_key] = {
                            'sources': [arr_sources[j] for j in current_idx],
                            'catalog_ids': sorted(int(arr_cats[j]) for j in current_idx),
                            'n_catalogs': len(current_idx),
                            'log_B_pos': current_log_B,
                        }

            # ─────────────────────────────────────────────────────────
            # PHASE 3: Swap refinement — local search, accept any swap
            # that strictly raises log(B_pos). Anchor (index 0) stays.
            # ─────────────────────────────────────────────────────────
            if len(current_idx) >= 3 and max_swap_iters > 0:
                for _ in range(max_swap_iters):
                    swapped = False
                    for m_pos in range(1, len(current_idx)):
                        m_arr_idx = current_idx[m_pos]
                        m_cat = int(arr_cats[m_arr_idx])
                        m_key = arr_keys[m_arr_idx]

                        best_swap_i = -1
                        best_swap_log_B = current_log_B
                        trial_base = current_idx[:m_pos] + current_idx[m_pos + 1:]

                        for cat_id, cand_indices in cand_indices_by_cat.items():
                            # A swap-in candidate must come from either m's
                            # catalog (replace m with a different source of
                            # the same catalog) or from an unused catalog.
                            if cat_id != m_cat and cat_id in used_cats:
                                continue
                            for i in cand_indices:
                                if arr_keys[i] in used_source_keys:
                                    continue
                                trial = np.array(trial_base + [i], dtype=np.int64)
                                trial_log_B = _calculate_log_B_pos_arrays(
                                    arr_ras[trial], arr_decs[trial], arr_sigmas[trial]
                                )
                                if trial_log_B > best_swap_log_B:
                                    best_swap_log_B = trial_log_B
                                    best_swap_i = i

                        if best_swap_i >= 0:
                            used_source_keys.discard(m_key)
                            used_cats.discard(m_cat)
                            current_idx = trial_base + [best_swap_i]
                            current_log_B = best_swap_log_B
                            used_cats.add(int(arr_cats[best_swap_i]))
                            used_source_keys.add(arr_keys[best_swap_i])
                            swapped = True
                            break  # restart scan from the beginning after a swap

                    if not swapped:
                        break

            # ─────────────────────────────────────────────────────────
            # PHASE 4: Dedup by frozenset of (catalog_id, source_id)
            # ─────────────────────────────────────────────────────────
            if len(current_idx) >= 2:
                final_sources = [arr_sources[i] for i in current_idx]
                final_cats = [int(arr_cats[i]) for i in current_idx]
                # Invariant check: one source per catalog in the hypothesis
                assert len(set(final_cats)) == len(final_cats), (
                    "Phase 4 invariant violated: duplicate catalog in hypothesis"
                )
                source_key = frozenset(arr_keys[i] for i in current_idx)
                existing = unique_hypotheses.get(source_key)
                if existing is None or current_log_B > existing['log_B_pos']:
                    unique_hypotheses[source_key] = {
                        'sources': final_sources,
                        'catalog_ids': sorted(final_cats),
                        'n_catalogs': len(final_cats),
                        'log_B_pos': current_log_B,
                    }

    all_hypotheses = list(unique_hypotheses.values())

    if len(all_hypotheses) > max_hypotheses:
        # Retain the strongest hypotheses by log(B_pos), not by catalog count
        all_hypotheses.sort(key=lambda h: h.get('log_B_pos', -np.inf), reverse=True)
        all_hypotheses = all_hypotheses[:max_hypotheses]

    return all_hypotheses


# ═══════════════════════════════════════════════════════════════════════════
# WRAPPER FUNCTION - Routes to appropriate strategy
# ═══════════════════════════════════════════════════════════════════════════

def generate_hypotheses_symmetric_knn(sources: List[Dict],
                                      catalog_sources: Dict,
                                      catalog_ids: List[int],
                                      config: Dict) -> List[Dict]:
    """
    Hypothesis generation with optional smart catalog selection.

    Strategy:
    - Small groups (<=20 sources): Exhaustive enumeration
    - Few catalogs (<=threshold): Current symmetric K-NN
    - Many catalogs (>threshold): Smart selection with hierarchical matching

    All catalogs are treated equally (symmetric).
    """
    n_sources = len(sources)
    n_catalogs = len(catalog_ids)

    if n_sources == 0:
        return []

    if n_catalogs < 2:
        return []

    # Small groups: exhaustive
    if n_sources <= config.get('hypothesis_exhaustive_threshold', 20):
        return generate_hypotheses_exhaustive(catalog_sources, catalog_ids, config.get('max_hypotheses_per_group', 100000))

    # Check threshold: do we need smart selection?
    smart_threshold = config.get('smart_catalog_selection_threshold', 6)

    if n_catalogs <= smart_threshold:
        # Few catalogs: use original K-NN (no smart selection overhead)
        return _generate_hypotheses_all_catalogs(
            sources, catalog_sources, catalog_ids, config
        )
    else:
        # Many catalogs: use smart selection with hierarchical matching
        return generate_hypotheses_smart_selection(
            sources, catalog_sources, catalog_ids, config
        )


def _build_group_arrays(spatial_group: List[Dict], config: Dict, pixel_id: int,
                        pixel_densities, pixel_coverage,
                        photometric_distributions: Optional[Dict] = None) -> Dict:
    """Pre-compute every per-source quantity used inside the per-hypothesis loop.

    The hot loop in calculate_budavari_posteriors_streaming evaluates 100k+
    hypotheses; without this cache each hypothesis rebuilds tiny numpy arrays
    from the source dict-list (np.array([s['ra'] for s in sources]) and
    similar) and re-runs cos/sin per call. Those allocations dominate wall
    time on dense slow groups.

    The returned dict carries:
      ra, dec, sigma_arcsec_pineau, sigma_rad_pineau, weights_pineau,
      sigma_rad_spurious, cos_dec, sin_ra_rad, cos_ra_rad, cat_id, source_id,
      source_to_idx (lookup for hypothesis -> indices),
      density_per_source (per-source density indexed by source position;
      replaces a per-hypothesis dict.get over cat_ids),
      log_lr_matrix (symmetric (n, n) per-source-pair photometric log-LR;
      None when photometric_distributions is unavailable).
    """
    n = len(spatial_group)
    ra = np.empty(n, dtype=np.float64)
    dec = np.empty(n, dtype=np.float64)
    sigma_arcsec_raw = np.empty(n, dtype=np.float64)
    cat_id_arr = np.empty(n, dtype=np.int64)
    src_id_arr = np.empty(n, dtype=np.int64)

    angular_resolutions = config['angular_resolutions']
    for i, s in enumerate(spatial_group):
        ra[i] = s['ra']
        dec[i] = s['dec']
        sigma_arcsec_raw[i] = s.get('pos_error', angular_resolutions[s['catalog_id']] / 3.0)
        cat_id_arr[i] = s['catalog_id']
        src_id_arr[i] = s['source_id']

    # Pineau path clip: [1e-10, 1e10] arcsec
    sigma_arcsec_pineau = np.clip(sigma_arcsec_raw, 1e-10, 1e10)
    sigma_rad_pineau = np.radians(sigma_arcsec_pineau / 3600.0)
    weights_pineau = 1.0 / (sigma_rad_pineau * sigma_rad_pineau)

    # Spurious-rate path floor: 0.01 arcsec
    sigma_arcsec_spurious = np.maximum(sigma_arcsec_raw, 0.01)
    sigma_rad_spurious = np.radians(sigma_arcsec_spurious / 3600.0)

    ra_rad = np.radians(ra)
    cos_dec = np.cos(np.radians(dec))
    sin_ra_rad = np.sin(ra_rad)
    cos_ra_rad = np.cos(ra_rad)

    source_to_idx = {(int(cat_id_arr[i]), int(src_id_arr[i])): i for i in range(n)}

    # Per-source density: catalog density in the pixel where THAT source lies
    # (boundary-buffer members come from neighbouring pixels). Pre-resolving here
    # keeps the prior hot path a pure fancy-index slice.
    density_per_source = np.full(n, 1.0, dtype=np.float64)
    if _local_density is not None:
        # density_estimator 'split': per-source adaptive density (2026-11-29)
        flat, offs = _local_density
        density_per_source = np.asarray(flat[offs[cat_id_arr] + src_id_arr], dtype=np.float64)
    elif pixel_densities is not None:
        cache: Dict[Tuple[int, int], float] = {}
        for i, s in enumerate(spatial_group):
            key = (int(s['pixel']), int(cat_id_arr[i]))
            if key not in cache:
                cache[key] = source_density(pixel_densities, key[0], key[1])
            density_per_source[i] = cache[key]

    # Per-source-pair photometric log-LR matrix. Each pair's LR contribution
    # depends only on the two source dicts and the histogram distributions
    # (not on the hypothesis), so pre-computing here once converts the
    # per-hypothesis O(n_hyp²) double Python loop in
    # calculate_photometric_bayes_factor into a single fancy-index sum.
    log_lr_matrix = None
    if photometric_distributions and 'q' in photometric_distributions and 'n' in photometric_distributions:
        q_dists = photometric_distributions['q']
        n_dists = photometric_distributions['n']
        log_lr_matrix = np.zeros((n, n), dtype=np.float64)
        for i in range(n):
            src1 = spatial_group[i]
            for j in range(i + 1, n):
                src2 = spatial_group[j]
                cat1_id = src1['catalog_id']
                cat2_id = src2['catalog_id']
                pair_key = (min(cat1_id, cat2_id), max(cat1_id, cat2_id))
                if pair_key not in q_dists:
                    continue
                mag_measurements = extract_magnitude_pair(src1, src2, cat1_id, cat2_id, config)
                if not mag_measurements:
                    continue
                q_dist = q_dists[pair_key]
                n_dist = n_dists.get(pair_key) if hasattr(n_dists, 'get') else (n_dists[pair_key] if pair_key in n_dists else None)
                if q_dist is None or n_dist is None:
                    continue
                q_prob = evaluate_histogram_probability(mag_measurements, q_dist)
                n_prob = evaluate_histogram_probability(mag_measurements, n_dist)
                if n_prob > 1e-20 and q_prob > 0:
                    lr = q_prob / max(n_prob, 1e-20)
                    contribution = float(np.log(np.clip(lr, 1e-10, 1e10)))
                elif q_prob > 1e-20:
                    contribution = 10.0
                else:
                    contribution = 0.0
                log_lr_matrix[i, j] = contribution
                log_lr_matrix[j, i] = contribution

    return {
        'ra': ra,
        'dec': dec,
        'sigma_arcsec_pineau': sigma_arcsec_pineau,
        'sigma_rad_pineau': sigma_rad_pineau,
        'sigma_rad_spurious': sigma_rad_spurious,
        'weights_pineau': weights_pineau,
        'cos_dec': cos_dec,
        'sin_ra_rad': sin_ra_rad,
        'cos_ra_rad': cos_ra_rad,
        'cat_id': cat_id_arr,
        'source_id': src_id_arr,
        'source_to_idx': source_to_idx,
        'density_per_source': density_per_source,
        'log_lr_matrix': log_lr_matrix,
    }


def assign_conflict_relative_probabilities(hypothesis_results: List[Dict]) -> None:
    """Set `relative_probability` on each hypothesis, in place (Option B').

        P_tilde_j = O_j / (1 + sum_{l : S_l & S_j != {}} O_l)

    The denominator runs only over hypotheses that CONFLICT with H_j, i.e. share
    at least one source, because only those are mutually exclusive with it. Two
    hypotheses over disjoint sources can both be true and must not be normalized
    against one another.

    Membership is packed into uint64 bit-words so the conflict test for one
    hypothesis is a single vectorized pass over the whole group; cost is
    O(n_hypotheses^2 / 64) word-ops per group, which is affordable because
    groups are small (median 4 hypotheses; largest ~34k).

    Non-finite or non-positive odds contribute 0 to the denominator, matching the
    treatment elsewhere in this module.
    """
    n_h = len(hypothesis_results)
    if not n_h:
        return
    src_index: Dict[Tuple[int, int], int] = {}
    member = []
    for r in hypothesis_results:
        bits = []
        for sc in r['sources']:
            key = (int(sc['catalog_id']), int(sc['source_id']))
            bi = src_index.get(key)
            if bi is None:
                bi = len(src_index)
                src_index[key] = bi
            bits.append(bi)
        member.append(bits)

    n_words = (len(src_index) + 63) // 64 or 1
    bitmat = np.zeros((n_h, n_words), dtype=np.uint64)
    for i, bits in enumerate(member):
        for bi in bits:
            bitmat[i, bi >> 6] |= np.uint64(1) << np.uint64(bi & 63)

    odds = np.array([r.get('B_total', 0.0) for r in hypothesis_results],
                    dtype=np.float64)
    odds[~np.isfinite(odds)] = 0.0
    odds[odds < 0.0] = 0.0

    for i in range(n_h):
        conflicts = np.any(np.bitwise_and(bitmat, bitmat[i]), axis=1)
        denom = 1.0 + float(odds[conflicts].sum())
        hypothesis_results[i]['relative_probability'] = (
            float(odds[i] / denom) if denom > 0.0 else 0.0)


def calculate_budavari_posteriors_streaming(spatial_group: List[Dict], config: Dict,
                                        pixel_id: int,
                                        photometric_distributions: Dict,
                                        pixel_densities: Dict,
                                        pixel_coverage: Dict) -> Tuple[List[Dict], float, int]:
    """Memory-efficient streaming calculation - NO matrix storage"""

    # Generate all match hypotheses for this spatial group
    all_hypotheses = generate_all_match_hypotheses(
      spatial_group, config)

    if not all_hypotheses:
        return [], 1.0, 0

    # Build per-source cache once for the entire group; the hot loop below
    # fancy-indexes into these arrays instead of rebuilding them per hypothesis.
    group_arrays = _build_group_arrays(spatial_group, config, pixel_id,
                                       pixel_densities, pixel_coverage,
                                       photometric_distributions=photometric_distributions)
    source_to_idx = group_arrays['source_to_idx']

    # Process each hypothesis with streaming distance calculation
    hypothesis_results = []

    for hypothesis in all_hypotheses:
        sources = hypothesis['sources']

        # Map hypothesis sources -> integer indices into group_arrays.
        indices = np.array(
            [source_to_idx[(int(s['catalog_id']), int(s['source_id']))] for s in sources],
            dtype=np.int64,
        )

        # Calculate Bayes factor with streaming distances (no matrix!)
        bf_components = calculate_budavari_bayes_factor_streaming(
            sources, config, pixel_id, photometric_distributions, pixel_densities, pixel_coverage,
            group_arrays=group_arrays, indices=indices,
        )

        # Calculate max separation with streaming approach
        max_sep = calculate_max_separation_streaming(sources,
                                                     group_arrays=group_arrays, indices=indices)

        result = {**hypothesis, **bf_components, 'max_separation': max_sep}
        hypothesis_results.append(result)

    # Edge case: identical coordinates across catalogs are definitionally
    # the same source. The independence assumption of the Budavari framework
    # breaks down for shared-astrometry sources, and the post-hoc
    # match_probability filter can reject legitimate sub-mas matches when
    # lambda is large in dense fields. Floor B_total = max(B_total, 1e3) only
    # on hypotheses that are top-natural for every source they contain
    # (per-source local maxima). Per-hypothesis flooring lifts subset
    # hypotheses above legitimate larger merges via group-normalised
    # posterior_probability; per-group flooring loses disjoint sub-mas pairs.
    # Local-max handles both: subset/superset (subset not local-max -> not
    # floored) and disjoint pairs (each pair top-natural for its sources ->
    # both floored). Floor of 1e3 is enough to clear the post-hoc threshold
    # (match_probability ~= 0.999) without distorting downstream odds.
    # NOTE: must run before the log_B_total computation below.
    n_floored = 0
    override_radius = config.get('exact_coordinate_match_override_radius', 1e-3)
    if config.get('exact_coordinate_match_override', True) and hypothesis_results:
        source_max_b = {}
        for r in hypothesis_results:
            b = r.get('B_total', 0.0)
            for s in r['sources']:
                key = (int(s['catalog_id']), int(s['source_id']))
                if b > source_max_b.get(key, -np.inf):
                    source_max_b[key] = b

        for r in hypothesis_results:
            b = r.get('B_total', 0.0)
            if b <= 0 or r['max_separation'] >= override_radius:
                continue
            if all(b >= source_max_b[(int(s['catalog_id']), int(s['source_id']))]
                   for s in r['sources']):
                r['B_total'] = max(b, 1e3)
                r['match_probability'] = r['B_total'] / (r['B_total'] + 1.0)
                n_floored += 1

    # Calculate posteriors in log-space for numerical stability
    log_B_totals = []
    for r in hypothesis_results:
        log_B = np.log(max(r['B_total'], 1e-300))
        log_B_totals.append(log_B)
        r['log_B_total'] = log_B

    # Log-sum-exp for evidence: log(1 + sum(B_i)) = log(1 + sum(exp(log_B_i)))
    if log_B_totals:
        max_log_B = max(log_B_totals)
        # Stable computation: log(1 + sum(exp(log_B_i)))
        sum_exp = sum(np.exp(log_B - max_log_B) for log_B in log_B_totals)
        log_evidence = max_log_B + np.log(np.exp(-max_log_B) + sum_exp)
    else:
        log_evidence = 0.0  # log(1)

    # Calculate posteriors
    for result in hypothesis_results:
        log_posterior = result['log_B_total'] - log_evidence
        result['posterior_probability'] = np.exp(np.clip(log_posterior, -700, 0))
        result['log_posterior'] = log_posterior
        result['posterior_odds'] = result['B_total']

    # ── Conflict-set normalization ("relative probability", Option B') ──────
    # The evidence above sums over EVERY hypothesis in the group. That is the
    # normalization for a mutually exclusive, exhaustive set, which this is not:
    # two hypotheses over disjoint source sets can both be true, and the global
    # assignment step below does accept them jointly. The valid denominator runs
    # only over hypotheses that CONFLICT with H_j, i.e. share at least one source.
    #
    #     P_tilde_j = O_j / (1 + sum_{l : S_l & S_j != {}} O_l)
    #
    # This is a proper posterior when the conflict set is a clique (the common
    # "several candidates competing for one source" case, and the configuration
    # NWAY normalizes over); a local relative probability otherwise. It is what
    # quality tiers and the UNSURE flag are computed from, and what is released.
    #
    # NOTE: posterior_probability above is deliberately RETAINED and remains the
    # greedy ranking key. Ranking on P_tilde would be Option B, which is unsafe:
    # each hypothesis gets its own denominator, so the ranking is no longer a
    # monotone transform of the odds and a hypothesis that can never be accepted
    # can still poison a good one's score. See eq10_validation/.
    assign_conflict_relative_probabilities(hypothesis_results)

    # Null hypothesis posterior
    null_posterior = np.exp(-log_evidence)

    return hypothesis_results, null_posterior, n_floored

def calculate_budavari_bayes_factor_streaming(sources: List[Dict], config: Dict,
                                pixel_id: int,
                                photometric_distributions: Dict,
                                pixel_densities: Dict,
                                pixel_coverage: Dict,
                                group_arrays: Optional[Dict] = None,
                                indices: Optional[np.ndarray] = None) -> Dict:
    """
    Calculate dimensionless odds for a match hypothesis.

    Computes (Budavári & Szalay 2008 prior; since 2026-09-28, see NEW_CHANGES.md):
        p_pos  = B_pos / (4π)^(n-1)            (positional density, sr^-(n-1))
        prior  = ρ* / ∏ρ_i, ρ* = f·min ρ_i     (sr^(n-1); calculate_log_prior_odds)
        odds   = p_pos × B_phot × prior        (dimensionless; no pixel area, no search volume)

    Returns B_total = odds (dimensionless) for posterior computation:
        P(H_i) = odds_i / (1 + Σ odds_j)

    References:
        - Pineau et al. 2017, A&A, 597, A89 (position likelihood)
        - Budavári & Szalay 2008, ApJ, 679, 301 (Bayesian framework)
    """

    if len(sources) < 2:
        return {'B_pos': 0.0, 'B_phot': 1.0, 'prior': 1.0, 'B_total': 0.0, 'match_probability': 0.0}

    # BUG #3 FIX: Validate config in multiprocessing context
    if config is None:
        return {'B_pos': 0.0, 'B_phot': -99, 'prior': -99, 'B_total': 0.0, 'match_probability': -99}

    min_threshold = config.get('min_bayes_factor_threshold', 1e-6)
    n = len(sources)

    # ===================================================================
    # 1. POSITION LIKELIHOOD (Pineau et al. 2017) — in sr^-(n-1) units
    # ===================================================================
    B_pos = calculate_pineau_position_likelihood(sources, config,
                                                 group_arrays=group_arrays, indices=indices)

    if B_pos < min_threshold:  # Early exit for bad positional matches
        return {'B_pos': B_pos, 'B_phot': -99, 'prior': -99, 'B_total': 0.0, 'match_probability': -99}

    # ===================================================================
    # 2. POSITIONAL DENSITY: B_pos / (4π)^(n-1)   [sr^-(n-1)]
    # ===================================================================
    # B_pos carries the full-sky normalisation in its 2^(n-1) factor; dividing by
    # (4π)^(n-1) gives the flat-sky Gaussian density of the n-1 offsets.
    log_B_pos = np.log(max(B_pos, 1e-300))
    log_B_n = log_B_pos - (n - 1) * LOG_4PI

    # ===================================================================
    # 3. PRIOR ODDS ρ*/∏ρ_i   [sr^(n-1)]  (Budavári & Szalay 2008)
    # ===================================================================
    if pixel_densities:
        log_prior = calculate_log_prior_odds(sources, config, pixel_densities,
                                             group_arrays=group_arrays, indices=indices)
    else:
        # No density info: odds undefined; keep the positional density alone.
        B_n = np.exp(np.clip(log_B_n, -700, 700))
        match_probability = B_n / (B_n + 1.0)
        return {'B_pos': B_pos, 'B_phot': -99, 'prior': -99, 'B_total': B_n, 'match_probability': match_probability}

    prior = log_prior  # output field 'prior' = natural log of ρ*/∏ρ_i (display only)
    log_lambda = -log_prior

    # Position-only odds (dimensionless)
    log_odds_pos = log_B_n - log_lambda
    odds_pos = np.exp(np.clip(log_odds_pos, -700, 700))
    posterior_pos_only = odds_pos / (odds_pos + 1.0)

    # Early exit using photo-skip threshold (Gate 1).
    # Skips B_phot computation when position-only posterior is already deep below
    # any plausible match. Threshold tests posterior_pos_only (group-independent).
    photo_skip_threshold = config.get('photo_skip_threshold',
                                      config.get('posterior_probability_threshold', 0.05))

    if posterior_pos_only < photo_skip_threshold * 0.1:
        match_probability = posterior_pos_only
        return {'B_pos': B_pos, 'B_phot': -99, 'prior': prior, 'B_total': odds_pos, 'match_probability': match_probability}

    # ===================================================================
    # 4. PHOTOMETRIC LIKELIHOOD
    # ===================================================================
    if photometric_distributions:
        B_phot = calculate_photometric_bayes_factor(sources, config, photometric_distributions,
                                                    group_arrays=group_arrays, indices=indices)
    else:
        match_probability = posterior_pos_only
        return {'B_pos': B_pos, 'B_phot': -99, 'prior': prior, 'B_total': odds_pos, 'match_probability': match_probability}

    # ===================================================================
    # 5. FINAL DIMENSIONLESS ODDS: odds = [B_pos/(4π)^(n-1)] × B_phot × ρ*/∏ρ_i
    # ===================================================================
    log_B_phot = np.log(max(B_phot, 1e-300))
    log_odds = log_B_n + log_B_phot - log_lambda
    odds = np.exp(np.clip(log_odds, -700, 700))

    match_probability = odds / (odds + 1.0)

    return {'B_pos': B_pos, 'B_phot': B_phot, 'prior': prior, 'B_total': odds, 'match_probability': match_probability}


import threading

class MemoryGuard:
    """Monitor available RAM and signal when it drops below a threshold.

    Uses /proc/meminfo on Linux; disabled on other platforms.
    Runs a lightweight polling thread that checks every `interval` seconds.
    """

    def __init__(self, min_available_gb: float = 20.0, interval: float = 5.0):
        self.min_available_bytes = int(min_available_gb * 1024**3)
        self.interval = interval
        self.triggered = threading.Event()
        self._stop = threading.Event()
        self._thread = None
        self._available = sys.platform == 'linux'

    def start(self):
        if not self._available:
            return
        self._thread = threading.Thread(target=self._monitor, daemon=True)
        self._thread.start()
        print(f"  Memory guard active: will pause if available RAM < {self.min_available_bytes / 1024**3:.0f} GB")

    def stop(self):
        self._stop.set()
        if self._thread is not None:
            self._thread.join(timeout=2)

    def _get_available_memory(self) -> int:
        try:
            with open('/proc/meminfo', 'r') as f:
                for line in f:
                    if line.startswith('MemAvailable:'):
                        return int(line.split()[1]) * 1024  # kB → bytes
        except (IOError, ValueError):
            pass
        return self.min_available_bytes + 1  # safe fallback

    def _monitor(self):
        while not self._stop.is_set():
            avail = self._get_available_memory()
            if avail < self.min_available_bytes:
                avail_gb = avail / 1024**3
                print(f"\n⚠ MEMORY GUARD: available RAM {avail_gb:.1f} GB < {self.min_available_bytes / 1024**3:.0f} GB threshold — pausing after current chunk")
                self.triggered.set()
                return
            self._stop.wait(self.interval)


def _reconstruct_sources_from_catalogs(
    selected_pairs: Dict[int, List[Tuple[int, int]]],
    catalog_paths: List[str],
) -> Dict[Tuple[int, int], Dict]:
    """Bulk-load source dicts from cached catalog parquets for Phase 3.

    `selected_pairs` maps each selected hypothesis index to its ordered list of
    (catalog_id, source_id) tuples (decoded from encoded_ids.bin). This helper
    reads the relevant rows from each cached catalog parquet — one bulk read
    per catalog — and returns a `{(cat_id, src_id) → source_dict}` lookup.

    The returned source dicts mirror the shape produced by
    `structured_array_to_dict_list`: standard fields (ra/dec/pos_error/
    catalog_id/source_id) plus magnitude/error fields with NaN entries dropped.
    """
    needed_per_cat: Dict[int, set] = defaultdict(set)
    for pairs in selected_pairs.values():
        for cat_id, src_id in pairs:
            needed_per_cat[cat_id].add(src_id)

    static_cols = ('ra', 'dec', 'pos_error', 'catalog_id', 'source_id', 'real_id')
    source_lookup: Dict[Tuple[int, int], Dict] = {}
    for cat_id, src_id_set in needed_per_cat.items():
        if not src_id_set:
            continue
        cat_path = catalog_paths[cat_id]
        cat_df = pd.read_parquet(
            cat_path,
            filters=[('source_id', 'in', list(src_id_set))],
        )
        for row in cat_df.itertuples(index=False):
            row_dict = row._asdict()
            src_id = int(row_dict['source_id'])
            sd = {
                'ra': float(row_dict['ra']),
                'dec': float(row_dict['dec']),
                'pos_error': float(row_dict['pos_error']),
                'catalog_id': cat_id,
                'source_id': src_id,
            }
            for col, val in row_dict.items():
                if col in static_cols:
                    continue
                if val is not None and not (isinstance(val, float) and np.isnan(val)):
                    sd[col] = val
            source_lookup[(cat_id, src_id)] = sd
    return source_lookup


def run_budavari_comprehensive_matching(group_chunk_paths: List[str],
                                    config: Dict,
                                    shared_data_dir: str,
                                    catalog_paths: List[str]) -> Tuple[set, List[Dict], int]:
    """Parallel comprehensive Bayesian matching with memory-efficient chunked streaming.

    Spatial groups are loaded from disk one chunk at a time — only one chunk's worth of
    groups (~1-2 GB) is in RAM during processing. Hypothesis dicts are streamed to parquet
    as workers return results; only lightweight data (posteriors + encoded source IDs) is
    kept in RAM for greedy selection.

    Peak RAM: ~1-2 GB per group chunk + ~4 GB for lightweight arrays.
    """

    print("Computing posteriors for all spatial groups...")
    n_cpus = config.get('n_cpus', 1)

    # ── Phase 1: Stream hypotheses to parquet, keep lightweight data in RAM ──
    # ENCODE_SHIFT is now module-level (worker side uses it too for IPC slimming)

    output_dir = Path(config['output_dir'])
    output_dir.mkdir(parents=True, exist_ok=True)
    hypotheses_parquet = output_dir / 'all_hypotheses.parquet'

    # Binary temp files for greedy selection — avoids growing Python lists in parent RAM
    accum_dir = tempfile.mkdtemp(prefix='lyra_accum_')
    posteriors_file = open(os.path.join(accum_dir, 'posteriors.bin'), 'wb')
    relprob_file = open(os.path.join(accum_dir, 'relprob.bin'), 'wb')
    encoded_ids_file = open(os.path.join(accum_dir, 'encoded_ids.bin'), 'wb')
    offsets_file = open(os.path.join(accum_dir, 'offsets.bin'), 'wb')
    offsets_file.write(struct.pack('q', 0))  # initial offset = 0
    encoded_ids_count = 0  # running count of encoded IDs written

    # Parquet streaming state
    parquet_writer = None
    write_buffer = []
    PARQUET_FLUSH_SIZE = 500_000
    n_hypotheses = 0
    total_floored = 0
    parquet_schema = None      # set from first batch; used to coerce subsequent batches

    def _flush_buffer():
        nonlocal parquet_writer, parquet_schema
        if not write_buffer:
            return
        chunk_df = pd.DataFrame(write_buffer)
        if parquet_schema is None:
            table = pa.Table.from_pandas(chunk_df, preserve_index=False)
            parquet_schema = table.schema
            parquet_writer = pq.ParquetWriter(str(hypotheses_parquet), parquet_schema)
        else:
            # Defensive: reorder/fill columns to match schema before cast.
            # pandas DataFrame column order depends on first row's dict keys, so
            # different hypothesis generators (exhaustive vs smart-selection) can
            # produce batches with different column orderings. pa.Table.cast is
            # positional + name-strict, so we align names explicitly here.
            schema_names = [f.name for f in parquet_schema]
            for name in schema_names:
                if name not in chunk_df.columns:
                    chunk_df[name] = None
            chunk_df = chunk_df[schema_names]
            table = pa.Table.from_pandas(chunk_df, preserve_index=False)
            table = table.cast(parquet_schema)
        parquet_writer.write_table(table)
        write_buffer.clear()
        del chunk_df, table

    def _accumulate(hypotheses, null_posterior, n_floored):
        nonlocal n_hypotheses, encoded_ids_count, total_floored
        total_floored += n_floored
        for hyp in hypotheses:
            # Binary temp files for greedy selection. Slim hypothesis dicts
            # carry `_encoded_source_ids` (list of int64) directly — no need
            # to re-encode from source dicts.
            posteriors_file.write(struct.pack('d', hyp['posterior_probability']))
            relprob_file.write(struct.pack(
                'd', float(hyp.get('relative_probability',
                                   hyp['posterior_probability']))))
            encoded_ids = hyp['_encoded_source_ids']
            for sid in encoded_ids:
                encoded_ids_file.write(struct.pack('q', sid))
                encoded_ids_count += 1
            offsets_file.write(struct.pack('q', encoded_ids_count))

            # Parquet row — scalar fields only. The heavy `sources` JSON column
            # (was ~95% of the parquet file size) and `catalog_ids` JSON column
            # are dropped here; Phase 3 reconstructs both for the ~73k selected
            # matches by decoding encoded_ids.bin and bulk-loading source rows
            # from the cached catalog parquets.
            row = {k: v for k, v in hyp.items()
                   if k != 'sources' and k != 'catalog_ids' and k != '_encoded_source_ids'}
            row['group_null_posterior'] = null_posterior
            write_buffer.append(row)
            n_hypotheses += 1

            if len(write_buffer) >= PARQUET_FLUSH_SIZE:
                _flush_buffer()

    # Process chunks — one executor for all chunks, one chunk loaded at a time
    total_multi = 0
    total_single = 0
    use_parallel = n_cpus > 1

    # Memory guard — graceful shutdown if available RAM drops below threshold
    mem_guard_gb = config.get('memory_guard_gb', 20.0)
    mem_guard = MemoryGuard(min_available_gb=mem_guard_gb)
    mem_guard.start()

    if use_parallel:
        # Move stable parent heap (config, mmap handles, photometric blob, etc.)
        # out of generational GC scanning. The parent reaches multi-GB RSS during
        # matching; without freeze, every gen2 collection traverses all of it,
        # producing visible pauses that block the executor result drain.
        gc.freeze()
        executor = ProcessPoolExecutor(
            max_workers=n_cpus,
            initializer=_init_bayesian_worker,
            initargs=(config, shared_data_dir)
        )
    else:
        _init_bayesian_worker(config, shared_data_dir)
        executor = None

    try:
        for chunk_idx, chunk_path in enumerate(group_chunk_paths):
            # Check memory guard between chunks
            if mem_guard.triggered.is_set():
                remaining = len(group_chunk_paths) - chunk_idx
                print(f"⚠ Memory guard triggered — stopping gracefully with {remaining} chunks remaining")
                print(f"  Processed {total_multi} multi + {total_single} single groups before stopping")
                break
            # Load one chunk from disk
            with open(chunk_path, 'rb') as f:
                chunk_groups = pickle.load(f)

            # Split into multi-source and single-source groups; sort multi-source
            # groups longest-first (LJF scheduling) so heavy groups dispatch early
            # and overlap with many small groups instead of finishing alone at the
            # tail. Free 10-20% wall-time win on long-tailed chunks.
            multi_tasks = [(gid, g) for gid, g in chunk_groups if len(g) >= 2]
            multi_tasks.sort(key=lambda t: len(t[1]), reverse=True)
            single_groups = [(gid, g) for gid, g in chunk_groups if len(g) == 1]
            del chunk_groups

            chunk_label = f"Chunk {chunk_idx + 1}/{len(group_chunk_paths)}"

            # Process multi-source groups
            if multi_tasks:
                if use_parallel:
                    # submit + as_completed: finished groups stream out the moment
                    # they're done instead of waiting in input order behind one slow
                    # giant. Eliminates head-of-line blocking on heterogeneous
                    # chunks (the 9.6h-vs-4.6h variance pattern in production).
                    # Output identity is unchanged — only the order results arrive
                    # at the parent changes; the binary accumulators and parquet
                    # write are append-only and order-independent.
                    # future_to_group lets us drop input-group references as
                    # tasks complete (otherwise multi_tasks would pin all groups
                    # in parent memory until the entire chunk finishes). After
                    # Step 2b the parent no longer needs source dicts at result
                    # time — Phase 3 reconstructs sources for selected matches
                    # only — but we still hold one reference per in-flight future.
                    future_to_group = {}
                    futures = []
                    for task in multi_tasks:
                        fut = executor.submit(process_single_spatial_group, task)
                        future_to_group[fut] = task[1]  # the spatial group
                        futures.append(fut)
                    for fut in tqdm(
                        as_completed(futures),
                        total=len(futures),
                        desc=f"B&S {chunk_label} (parallel)"
                    ):
                        result = fut.result()
                        future_to_group.pop(fut, None)  # release input-group reference
                        if result is not None:
                            group_results, null_posterior, n_floored = result
                            _accumulate(group_results, null_posterior, n_floored)
                            del group_results, result
                    del futures, future_to_group
                else:
                    for task in tqdm(multi_tasks, desc=f"B&S {chunk_label} (serial)"):
                        result = process_single_spatial_group(task)
                        if result:
                            group_results, null_posterior, n_floored = result
                            _accumulate(group_results, null_posterior, n_floored)
                            del group_results, result

            # Process single-source groups (no parallelism needed — trivial)
            for group_id, single_source_group in single_groups:
                source = single_source_group[0]
                encoded_id = int(source['catalog_id']) * ENCODE_SHIFT + int(source['source_id'])
                isolated_hypothesis = {
                    'group_id': group_id,
                    '_encoded_source_ids': [encoded_id],
                    'n_catalogs': 1,
                    'B_pos': 1.0,
                    'B_phot': 1.0,
                    'prior': 1.0,
                    'B_total': 1.0,
                    'posterior_probability': 1.0,
                    'relative_probability': 1.0,
                    'match_probability': 1.0,
                    'log_posterior': 0.0,
                    'posterior_odds': 1.0,
                    'rank': 1,
                    'is_best_match': True,
                    'max_separation': 0.0,
                    'group_size': 1,
                }
                _accumulate([isolated_hypothesis], 0.0, 0)

            total_multi += len(multi_tasks)
            total_single += len(single_groups)
            del multi_tasks, single_groups

            print(f"  {chunk_label}: {total_multi} multi + {total_single} single groups processed so far")

    finally:
        mem_guard.stop()
        if executor is not None:
            executor.shutdown(wait=True)
        # Ensure binary accumulators are closed even on error
        for f in (posteriors_file, relprob_file, encoded_ids_file, offsets_file):
            if not f.closed:
                f.close()
        # Flush and close parquet writer even on error
        try:
            _flush_buffer()
        except Exception:
            pass
        if parquet_writer is not None:
            try:
                parquet_writer.close()
            except Exception:
                pass

    print(f"Total: {total_multi} multi-source groups + {total_single} isolated sources")
    print(f"Streamed {n_hypotheses} hypotheses to {hypotheses_parquet}")
    print(f"Sub-mas safety-net floor fired on {total_floored} hypotheses")

    # Read back binary accumulators as numpy arrays
    posteriors_arr = np.fromfile(os.path.join(accum_dir, 'posteriors.bin'), dtype=np.float64)
    encoded_arr = np.fromfile(os.path.join(accum_dir, 'encoded_ids.bin'), dtype=np.int64)
    offsets_arr = np.fromfile(os.path.join(accum_dir, 'offsets.bin'), dtype=np.int64)

    # ── Persist per-hypothesis source IDs (instrumentation only; no logic change) ──
    # Row-aligned with all_hypotheses.parquet: hypothesis i owns the encoded IDs
    # encoded[offsets[i]:offsets[i+1]]. `_accumulate` appends to the binary
    # accumulators and to the parquet write buffer in the same order, so parquet
    # row i and slice i here are the same hypothesis.
    # Decode with: catalog_id = sid // ENCODE_SHIFT, source_id = sid % ENCODE_SHIFT.
    #
    # Without this, the hypothesis-level conflict graph is destroyed at the end of
    # the run (the accumulator dir is removed below), and post-hoc analyses that
    # need it — conflict-set normalisation, exact partition marginals, the
    # cross-group/pixel-boundary conflict audit — require a full re-run.
    # Cost: ~5 GB on disk. Writes are wrapped so that a failure here (e.g. disk
    # full) warns but never aborts a multi-hour run.
    if config.get('persist_hypothesis_source_ids', True):
        try:
            encoded_arr.tofile(str(output_dir / 'hypothesis_encoded_ids.bin'))
            offsets_arr.tofile(str(output_dir / 'hypothesis_offsets.bin'))
            with open(output_dir / 'hypothesis_ids_meta.json', 'w') as _meta_f:
                json.dump({
                    'n_hypotheses': int(len(offsets_arr) - 1),
                    'n_encoded_ids': int(len(encoded_arr)),
                    'encode_shift': int(ENCODE_SHIFT),
                    'dtype': 'int64',
                    'row_aligned_with': 'all_hypotheses.parquet',
                    'layout': 'hypothesis i owns encoded[offsets[i]:offsets[i+1]]',
                    'decode': 'catalog_id = sid // encode_shift; source_id = sid % encode_shift',
                }, _meta_f, indent=2)
            print(f"Persisted hypothesis source IDs: {len(encoded_arr):,} ids for "
                  f"{len(offsets_arr) - 1:,} hypotheses "
                  f"({(encoded_arr.nbytes + offsets_arr.nbytes) / 1e9:.2f} GB)")
        except Exception as _persist_err:
            print(f"  WARNING: could not persist hypothesis source IDs: {_persist_err}")

    shutil.rmtree(accum_dir, ignore_errors=True)

    mem_mb = (posteriors_arr.nbytes + encoded_arr.nbytes + offsets_arr.nbytes) / 1e6
    print(f"Lightweight selection data: {mem_mb:.0f} MB in RAM")

    # ── Phase 2: Greedy global assignment on lightweight data ──
    print("Solving global source assignment...")
    # Deterministic ordering: sort by posterior descending, breaking ties with a
    # collision-resistant signature of each hypothesis's FULL encoded-id set. The
    # binary accumulator is appended in non-deterministic worker-completion order,
    # and ~half of production posteriors pile up at the exp(-700) clip floor (exact
    # ties), so np.argsort alone resolved those ties by arrival order → run-to-run
    # source-count drift. The signature is order-independent (XOR/sum reduceat over
    # the per-hypothesis id span) so equal-posterior hypotheses get a fixed order
    # regardless of arrival timing. Two independent reductions make a tie require a
    # ~2^-128 double hash collision. Stays fully vectorized (no per-row Python).
    if len(posteriors_arr) == 0:
        sorted_indices = np.empty(0, dtype=np.intp)
    else:
        starts = offsets_arr[:-1]
        mixed = _mix64(encoded_arr)
        xor_sig = np.bitwise_xor.reduceat(mixed, starts)
        sum_sig = np.add.reduceat(mixed, starts)
        sorted_indices = np.lexsort((sum_sig, xor_sig, posteriors_arr))[::-1]

    selected_global_indices = []
    used_sources = set()
    # Gate 3 (acceptance) filters match_probability at Phase 3. Gate 2 (the UNSURE
    # flag) is now structural and takes no threshold — see after the loop.
    legacy_threshold = config.get('posterior_probability_threshold', 0.05)
    acceptance_threshold = config.get('acceptance_threshold', legacy_threshold)

    for rank in range(len(sorted_indices)):
        idx = int(sorted_indices[rank])
        start, end = int(offsets_arr[idx]), int(offsets_arr[idx + 1])
        src_ids = encoded_arr[start:end].tolist()

        # Greedy conflict check (single-source hypotheses never conflict)
        if len(src_ids) > 1:
            if any(s in used_sources for s in src_ids):
                continue
            used_sources.update(src_ids)

        selected_global_indices.append(idx)

    # ── Gate 2 (UNSURE flag) — STRUCTURAL, no threshold ──
    # A single-catalog source is tiered UNSURE when at least one candidate
    # association was evaluated for it and none was accepted; ISOLATED means no
    # cross-catalog counterpart was ever considered. Both tiers are unmatched
    # single-catalog sources; the label only records whether the matching looked.
    #
    # The previous rule fired when a source appeared in ANY hypothesis whose
    # relative probability fell below `unsure_threshold` (1e-50 in practice), so
    # it flagged sources sitting next to HOPELESS candidates rather than sources
    # that nearly matched. Measured on the 2026-08-31 release, it caught 259 of
    # the 743 sources whose best evaluated hypothesis reached P_rel >= 0.5 and
    # put the other 484 in ISOLATED — close to uncorrelated with its own name.
    #
    # Restricted to hypotheses with >= 2 sources so that single-source bookkeeping
    # hypotheses (isolated groups) never count as "evaluated".
    # "Accepted" means passing Gate 3 below, not merely greedy-selected: members
    # of selected hypotheses that Gate 3 rejects were evaluated and are UNSURE
    # (paper Sect. 3.3.6; fixed 2026-10-03, they were tiered ISOLATED before).
    # Since 2026-10-05 only CREDIBLE candidates count (evidence-based): a hypothesis
    # makes its members "evaluated" only if its match_probability (P_match) is at
    # least unsure_min_match_probability (default 0.1). Hopeless candidates (e.g.
    # anything inside a large gamma-ray / BAT search radius) no longer make a
    # source UNSURE, so the label does not depend on the search radius.
    _sizes = np.diff(offsets_arr)
    _min_pm = float(config.get('unsure_min_match_probability', 0.1))
    _pm = pq.read_table(str(hypotheses_parquet), columns=['match_probability']).column(0).to_numpy(
        zero_copy_only=False).astype(np.float64)
    _credible = (_sizes >= 2) & np.isfinite(_pm) & (_pm >= _min_pm)
    _evaluated = np.unique(encoded_arr[np.repeat(_credible, _sizes)])
    del _sizes, _pm, _credible

    del posteriors_arr, sorted_indices, used_sources
    print(f"Selected {len(selected_global_indices)} matches after global assignment")

    # ── Phase 3: Reconstruct selected matches from binaries + cached catalogs ──
    # The parquet now carries scalar fields only (sources/catalog_ids JSON
    # columns dropped in Step 2b). We rebuild source dicts by decoding the
    # binary encoded_ids.bin for selected indices and bulk-loading source
    # rows from the cached catalog parquets.
    selected_set = set(selected_global_indices)

    # Step A: decode (cat_id, source_id) tuples per selected hypothesis.
    selected_pairs: Dict[int, List[Tuple[int, int]]] = {}
    for idx in selected_global_indices:
        start = int(offsets_arr[idx])
        end = int(offsets_arr[idx + 1])
        selected_pairs[idx] = [
            (int(sid // ENCODE_SHIFT), int(sid % ENCODE_SHIFT))
            for sid in encoded_arr[start:end]
        ]
    del selected_global_indices, encoded_arr, offsets_arr

    # Step B: bulk-load source rows from cached catalog parquets.
    source_lookup = _reconstruct_sources_from_catalogs(selected_pairs, catalog_paths)

    # Step C: read parquet scalar rows + attach reconstructed sources.
    selected_matches = []
    accepted_ids = []
    pf = pq.ParquetFile(str(hypotheses_parquet))
    row_offset = 0
    for batch in pf.iter_batches(batch_size=PARQUET_FLUSH_SIZE):
        batch_len = batch.num_rows
        batch_end = row_offset + batch_len
        local_indices = [i - row_offset for i in range(row_offset, batch_end) if i in selected_set]
        if local_indices:
            df = batch.to_pandas()
            for local_idx in local_indices:
                global_idx = row_offset + local_idx
                row = df.iloc[local_idx].to_dict()
                # Gate 3 (acceptance): tests group-independent match_probability.
                # Filters out selected hypotheses whose B_total is too small to
                # constitute a real match.
                if row.get('match_probability', 0) >= acceptance_threshold:
                    pairs = selected_pairs[global_idx]
                    row['sources'] = [source_lookup[(c, s)] for c, s in pairs]
                    row['catalog_ids'] = sorted({c for c, _ in pairs})
                    selected_matches.append(row)
                    if len(pairs) > 1:
                        accepted_ids.extend(c * ENCODE_SHIFT + s for c, s in pairs)
            del df
        row_offset += batch_len

    del selected_set, selected_pairs, source_lookup

    print(f"After acceptance_threshold {acceptance_threshold}: {len(selected_matches)} matches")

    # ── Gate 2 (UNSURE flag), completed: evaluated minus members of ACCEPTED matches ──
    if accepted_ids:
        _accepted = np.unique(np.asarray(accepted_ids, dtype=np.int64))
        _evaluated = np.setdiff1d(_evaluated, _accepted, assume_unique=True)
        del _accepted
    del accepted_ids
    close_call_set = {(int(sid // ENCODE_SHIFT), int(sid % ENCODE_SHIFT))
                      for sid in _evaluated}
    print(f"UNSURE candidates (evaluated, no association accepted): "
          f"{len(close_call_set):,}")
    del _evaluated

    return close_call_set, selected_matches, n_hypotheses, total_floored


def collect_unmatched_sources(catalogs: List[pd.DataFrame], matches: List[Dict]) -> List[Dict]:
    """Collect sources that weren't part of any match"""
    # Get all matched source IDs
    matched_source_ids = set()
    for match in matches:
        for source in match['sources']:
            matched_source_ids.add((source['catalog_id'], source['source_id']))

    # Pre-group matched source IDs by catalog — O(M) once instead of O(109 x M)
    matched_by_cat = defaultdict(set)
    for cid, sid in matched_source_ids:
        matched_by_cat[cid].add(sid)

    # Collect unmatched sources
    unmatched_sources = []
    for cat_id, catalog in enumerate(catalogs):
        matched_sids_this_cat = matched_by_cat[cat_id]

        # Use source_id column (sequential 0..N-1) for filtering, not DataFrame index
        all_sids = set(catalog['source_id'].values)
        unmatched_sids = all_sids - matched_sids_this_cat

        if len(unmatched_sids) == 0:
            continue

        # Filter catalog to unmatched sources using source_id column
        unmatched_mask = catalog['source_id'].isin(unmatched_sids)
        unmatched_df = catalog[unmatched_mask].copy()

        # Preserve existing catalog_id, source_id, and set original_index from source_id
        unmatched_df['catalog_id'] = cat_id
        unmatched_df['original_index'] = unmatched_df['source_id']

        # Convert to list of dicts (much faster than iterrows)
        unmatched_list = unmatched_df.to_dict('records')
        unmatched_sources.extend(unmatched_list)

    return unmatched_sources


def _build_match_kdtree(matches: List[Dict],
                        match_filter: Optional[Callable[[int, Dict], bool]] = None
                        ) -> Optional[Tuple]:
    """Flatten match-sources into Cartesian unit-sphere coords for cKDTree.

    Returns (tree, match_xyz, flat_match_idx, flat_cat, flat_sigma) or None
    if no sources qualify. `match_filter(idx, match) -> bool` selects which
    matches contribute their sources; default (None) includes all.
    """
    flat_match_idx: List[int] = []
    flat_ra: List[float] = []
    flat_dec: List[float] = []
    flat_cat: List[int] = []
    flat_sigma: List[float] = []
    for m_idx, match in enumerate(matches):
        if match_filter is not None and not match_filter(m_idx, match):
            continue
        for s in match.get('sources', []):
            flat_match_idx.append(m_idx)
            flat_ra.append(float(s['ra']))
            flat_dec.append(float(s['dec']))
            flat_cat.append(int(s['catalog_id']))
            flat_sigma.append(float(s['pos_error']))

    if not flat_ra:
        return None

    flat_ra_arr = np.asarray(flat_ra, dtype=np.float64)
    flat_dec_arr = np.asarray(flat_dec, dtype=np.float64)
    cos_dec = np.cos(np.radians(flat_dec_arr))
    match_xyz = np.column_stack([
        np.cos(np.radians(flat_ra_arr)) * cos_dec,
        np.sin(np.radians(flat_ra_arr)) * cos_dec,
        np.sin(np.radians(flat_dec_arr)),
    ])
    tree = cKDTree(match_xyz)
    return (
        tree,
        match_xyz,
        np.asarray(flat_match_idx, dtype=np.int64),
        np.asarray(flat_cat, dtype=np.int64),
        np.asarray(flat_sigma, dtype=np.float64),
    )


def _ang_to_chord(arcsec: float) -> float:
    """Convert angular separation (arcsec) to chord distance on unit sphere."""
    return 2.0 * np.sin(np.radians(arcsec / 3600.0) / 2.0)


def _zone_qualifies(sep_arcsec: float, sigma_a: float, sigma_b: float,
                    relaxed_threshold: float, mahalanobis_threshold: float) -> bool:
    """Single-rule acceptance test: Mahalanobis-d < mahalanobis_threshold,
    bounded by the outer relaxed_threshold cutoff.

    Replaced the two-zone σ-asymmetry heuristic on 2026-05-09 (astro-validated).
    The Mahalanobis distance d = sep / √(σ_a² + σ_b²) is the framework's own
    chi² test (chi² = d²) applied post-hoc — principled rather than heuristic.
    Default threshold 2.0 corresponds to Rayleigh 86.5% credibility region.

    Rejects on bad σ values (zero, negative, or NaN). Zero/negative caught by
    `sigma <= 0`. NaN slips past that guard (NaN <= 0 is False) but
    `sep / sqrt(NaN² + σ²) = NaN`, and `NaN < threshold` is False, so the
    final return correctly rejects. Belt-and-suspenders.
    """
    if sep_arcsec >= relaxed_threshold:
        return False
    if sigma_a <= 0 or sigma_b <= 0:
        return False
    d = sep_arcsec / np.sqrt(sigma_a ** 2 + sigma_b ** 2)
    return d < mahalanobis_threshold


def _consolidate_small_matches(
    matches: List[Dict],
    consolidate_max_n_cats: int,
    relaxed_threshold_arcsec: float,
    mahalanobis_threshold: float,
) -> Tuple[List[Dict], int]:
    """Pass 1 of reattach: consume small matches into larger winning matches.

    For each match with n_catalogs ≤ consolidate_max_n_cats, search for winning
    matches with n_catalogs > consolidate_max_n_cats whose members include any
    cross-catalog source within the relaxed threshold AND satisfy the
    Mahalanobis-d criterion (`_zone_qualifies`). If exactly one winning match
    qualifies (single-winner uniqueness), the small match is consumed: its
    sources are appended to the winning match's `sources` list, and the small
    match is removed from `matches`.

    The consumed match's per-hypothesis evidence (n_way, B_total, posterior,
    source_ids) is recorded in `consumed_subhypothesis_evidence` on the
    winning match for output traceability.

    Returns: (modified matches list, count of consumed matches).
    """
    if consolidate_max_n_cats <= 0 or not matches:
        return matches, 0

    # KD-tree over LARGE match members only (potential consumption targets).
    tree_data = _build_match_kdtree(
        matches,
        match_filter=lambda i, m: int(m.get('n_catalogs', 0)) > consolidate_max_n_cats,
    )
    if tree_data is None:
        return matches, 0
    tree, match_xyz, flat_match_idx, flat_cat, flat_sigma = tree_data

    chord_relaxed = _ang_to_chord(relaxed_threshold_arcsec)

    # Iterate small matches. Track which match indices to drop (cannot mutate
    # `matches` during iteration without invalidating tree's match-idx mapping).
    consumed_indices: set = set()
    for s_idx, small_match in enumerate(matches):
        if int(small_match.get('n_catalogs', 0)) > consolidate_max_n_cats:
            continue
        if s_idx in consumed_indices:
            continue
        small_sources = small_match.get('sources', [])
        if not small_sources:
            continue
        small_cats = {int(s['catalog_id']) for s in small_sources}

        # All-pairs check: for each member of the small match, find candidate
        # winning matches and accumulate qualifying target indices.
        candidate_target_idxs: set = set()

        for s in small_sources:
            s_ra = float(s['ra'])
            s_dec = float(s['dec'])
            s_cat = int(s['catalog_id'])
            s_sigma = float(s.get('pos_error', np.nan))

            s_cos_dec = np.cos(np.radians(s_dec))
            s_xyz = np.array([
                np.cos(np.radians(s_ra)) * s_cos_dec,
                np.sin(np.radians(s_ra)) * s_cos_dec,
                np.sin(np.radians(s_dec)),
            ])

            outer_idxs = tree.query_ball_point(s_xyz, r=chord_relaxed)
            if not outer_idxs:
                continue

            cross_cat_mask = flat_cat[outer_idxs] != s_cat
            if not cross_cat_mask.any():
                continue
            cross_idxs = np.asarray(outer_idxs)[cross_cat_mask]

            d_xyz = match_xyz[cross_idxs] - s_xyz
            chord_dists = np.sqrt((d_xyz * d_xyz).sum(axis=1))
            # Exact chord -> angular conversion: angle = 2·arcsin(chord/2).
            # Small-angle approximation (chord ≈ angle) error is sub-nano-arcsec
            # at default 0.1″ threshold, but degrades visibly at threshold ≥ 1″
            # (e.g. ~0.002″ error at 10″). Use exact form for robustness if
            # users raise relaxed_threshold for shallow X-ray catalog work.
            sep_arcsec_arr = np.degrees(2.0 * np.arcsin(chord_dists / 2.0)) * 3600.0

            for k, sep in enumerate(sep_arcsec_arr):
                i = int(cross_idxs[k])
                target_idx = int(flat_match_idx[i])
                # Defensive: small matches are filtered out of the tree via
                # `match_filter`, so target_idx should never equal s_idx and
                # never be in consumed_indices (consumed_indices only ever
                # contains small-match indices, all excluded from the tree).
                # Belt-and-suspenders against future code changes that might
                # break the filter invariant.
                if target_idx == s_idx:
                    continue
                if target_idx in consumed_indices:
                    continue
                # at most one source per catalog in an association (2026-10-03)
                if small_cats & {int(x['catalog_id']) for x in matches[target_idx].get('sources', [])}:
                    continue
                neighbor_sigma = float(flat_sigma[i])
                if _zone_qualifies(
                    float(sep), s_sigma, neighbor_sigma,
                    relaxed_threshold_arcsec, mahalanobis_threshold,
                ):
                    candidate_target_idxs.add(target_idx)

        if len(candidate_target_idxs) == 1:
            target_idx = candidate_target_idxs.pop()
            target = matches[target_idx]
            # Consume: append small match's sources to target.
            target.setdefault('sources', []).extend(small_sources)
            # Provenance — astro's "non-negotiable" requirement.
            # Cast B_total and posterior to Python float — they originate from
            # numpy.float64 in Bayesian computation; json.dumps can't serialize
            # numpy scalars. Source_ids cast to int already.
            b_total_val = small_match.get('B_total')
            posterior_val = small_match.get('posterior_probability')
            evidence = {
                'n_way': int(small_match.get('n_catalogs', len(small_sources))),
                'B_total': float(b_total_val) if b_total_val is not None else None,
                'posterior_probability': (
                    float(posterior_val) if posterior_val is not None else None
                ),
                'source_ids': [int(s.get('source_id', -1)) for s in small_sources],
            }
            target.setdefault('consumed_subhypothesis_evidence', []).append(evidence)
            consumed_indices.add(s_idx)

    if not consumed_indices:
        return matches, 0

    # Filter out consumed matches.
    out_matches = [m for i, m in enumerate(matches) if i not in consumed_indices]
    return out_matches, len(consumed_indices)


def _attach_orphans_to_matches(
    matches: List[Dict],
    unmatched_sources: List[Dict],
    relaxed_threshold_arcsec: float,
    mahalanobis_threshold: float,
) -> Tuple[List[Dict], List[Dict], int]:
    """Pass 2 of reattach: attach unmatched sources to winning matches.

    For each unmatched source, find winning matches with cross-catalog members
    within the relaxed threshold satisfying the Mahalanobis-d criterion. If
    exactly one winning match qualifies, attach the source. See
    `astrometric_coincidence_reattach` docstring for the framework rationale.

    Returns: (modified matches, remaining unmatched, count attached).
    """
    if not matches or not unmatched_sources or relaxed_threshold_arcsec <= 0:
        return matches, unmatched_sources, 0

    tree_data = _build_match_kdtree(matches)
    if tree_data is None:
        return matches, unmatched_sources, 0
    tree, match_xyz, flat_match_idx, flat_cat, flat_sigma = tree_data

    chord_relaxed = _ang_to_chord(relaxed_threshold_arcsec)
    # catalogs present in each match: an association holds at most one source
    # per catalog (paper Sect. 3.3.2), so a match that already has the orphan's
    # catalog cannot take it (2026-10-03).
    match_cats = [{int(s['catalog_id']) for s in m.get('sources', [])} for m in matches]

    keep_unmatched: List[Dict] = []
    n_attached = 0

    for u in unmatched_sources:
        u_ra = float(u['ra'])
        u_dec = float(u['dec'])
        u_cat = int(u['catalog_id'])
        u_sigma = float(u.get('pos_error', np.nan))

        u_cos_dec = np.cos(np.radians(u_dec))
        u_xyz = np.array([
            np.cos(np.radians(u_ra)) * u_cos_dec,
            np.sin(np.radians(u_ra)) * u_cos_dec,
            np.sin(np.radians(u_dec)),
        ])

        outer_idxs = tree.query_ball_point(u_xyz, r=chord_relaxed)
        if not outer_idxs:
            keep_unmatched.append(u)
            continue

        cross_cat_mask = flat_cat[outer_idxs] != u_cat
        if not cross_cat_mask.any():
            keep_unmatched.append(u)
            continue

        cross_idxs = np.asarray(outer_idxs)[cross_cat_mask]
        d_xyz = match_xyz[cross_idxs] - u_xyz
        chord_dists = np.sqrt((d_xyz * d_xyz).sum(axis=1))
        # Exact chord -> angular conversion: angle = 2·arcsin(chord/2). See
        # _consolidate_small_matches for the full rationale.
        sep_arcsec = np.degrees(2.0 * np.arcsin(chord_dists / 2.0)) * 3600.0

        # Paper Sect. 3.3.7: the test uses the NEAREST cross-catalog member of
        # each nearby match (2026-10-03; any qualifying member before).
        nearest: Dict[int, Tuple[float, float]] = {}
        for k, sep in enumerate(sep_arcsec):
            i = int(cross_idxs[k])
            m_idx = int(flat_match_idx[i])
            if m_idx not in nearest or sep < nearest[m_idx][0]:
                nearest[m_idx] = (float(sep), float(flat_sigma[i]))
        candidate_match_idxs = {
            m_idx for m_idx, (sep, neighbor_sigma) in nearest.items()
            if _zone_qualifies(sep, u_sigma, neighbor_sigma,
                               relaxed_threshold_arcsec, mahalanobis_threshold)
        }

        # single winner, and the winner must not already hold the orphan's catalog
        if len(candidate_match_idxs) == 1 and u_cat not in match_cats[next(iter(candidate_match_idxs))]:
            m_idx = candidate_match_idxs.pop()
            target = matches[m_idx]
            target.setdefault('sources', []).append(u)
            target.setdefault('astrometric_coincidence_attached_sources', []).append(
                int(u.get('source_id', -1))
            )
            match_cats[m_idx].add(u_cat)
            n_attached += 1
        else:
            keep_unmatched.append(u)

    return matches, keep_unmatched, n_attached


def astrometric_coincidence_reattach(
    matches: List[Dict],
    unmatched_sources: List[Dict],
    relaxed_threshold_arcsec: float,
    mahalanobis_threshold: float,
    consolidate_max_n_cats: int = 2,
) -> Tuple[List[Dict], List[Dict], int, int]:
    """Post-greedy domain-knowledge override for asymmetric tight+loose orphans
    AND small-match consolidation.

    Two-pass design:
      Pass 1 — Consolidation: small matches (n_catalogs ≤ consolidate_max_n_cats)
        are consumed into larger winning matches when the Mahalanobis-d test
        accepts. Provenance recorded in `consumed_subhypothesis_evidence` on
        the winning match.
      Pass 2 — Orphan attach: unmatched sources are attached to winning matches
        using the same Mahalanobis-d test. Source IDs recorded in
        `astrometric_coincidence_attached_sources` on the winning match.

    Pass 1 runs first because consuming small matches near orphans removes
    "transient candidates" that would otherwise block the orphan's single-winner
    uniqueness check in Pass 2.

    The Pineau framework correctly punishes asymmetric loose-σ pairs: when one
    catalog has σ much larger than the cross-catalog separation, B_pos is small
    and the orphan/small-match loses to the tight-bundle hypothesis without it.
    This is the right Bayesian answer under the framework's marginal density
    prior. However, the framework's chi² test (= d²) is computed in-greedy
    and may have been pruned by smart-catalog-selection or lost greedy to a
    competing partition. This function re-applies the same chi² test post-hoc
    on the surviving match set, where it can recover orphans the framework
    missed without re-litigating decisions the framework correctly made.

    Single acceptance rule (replaced 2026-05-09 two-zone σ-asymmetry heuristic):
      - sep ≥ relaxed_threshold_arcsec: never attach (outer search bound)
      - sep < relaxed_threshold AND d = sep / √(σ_a² + σ_b²) < mahalanobis_threshold:
        attach if exactly one winning match qualifies (single-winner uniqueness)

    Default mahalanobis_threshold = 1.5 corresponds to Rayleigh ~67%
    credibility region (≈1σ-equivalent coverage in 2-D). Conservative.
    Other reasonable values: 2.0 (Rayleigh 86.5%), 2.45 (≈95%/2σ-equivalent).
    Astro-validated as a decision threshold for AGN-DB-style cross-matching at
    sub-arcsec scales.

    Neither pass updates `n_catalogs` or recomputes `quality_tier` — those
    reflect the framework's original Bayesian evidence. Domain-knowledge
    augmentation is recorded via dedicated provenance fields.

    Returns:
        (modified matches, remaining unmatched, n_attached_orphans, n_consumed_matches)
    """
    # Pass 1: consolidation (no-op if consolidate_max_n_cats == 0)
    matches, n_consumed = _consolidate_small_matches(
        matches,
        consolidate_max_n_cats,
        relaxed_threshold_arcsec,
        mahalanobis_threshold,
    )

    # Pass 2: orphan attach (against now-consolidated matches)
    matches, unmatched_sources, n_attached = _attach_orphans_to_matches(
        matches,
        unmatched_sources,
        relaxed_threshold_arcsec,
        mahalanobis_threshold,
    )

    return matches, unmatched_sources, n_attached, n_consumed


def preindex_spatial_groups_by_catalog_pairs(spatial_groups: List[List[Dict]]) -> Dict[Tuple[int, int], List[int]]:
    """Build index mapping catalog pairs to relevant group indices (single pass)."""
    catalog_pair_index = defaultdict(list)
    for group_idx, group in enumerate(spatial_groups):
        group_catalog_ids = sorted({s['catalog_id'] for s in group})
        for i in range(len(group_catalog_ids)):
            for j in range(i + 1, len(group_catalog_ids)):
                catalog_pair_index[(group_catalog_ids[i], group_catalog_ids[j])].append(group_idx)
    return dict(catalog_pair_index)


def compute_q_distribution_from_matches(spatial_groups: List[List[Dict]], cat1_id: int, cat2_id: int, config: Dict,
                                        catalog_pair_index: Optional[Dict] = None) -> Dict:
    """Extract q(m) from spatially matched sources only"""
    q_data = []

    # Use pre-built index if available, otherwise scan all groups
    if catalog_pair_index is not None:
        pair_key = (min(cat1_id, cat2_id), max(cat1_id, cat2_id))
        relevant_indices = catalog_pair_index.get(pair_key, [])
        groups_to_process = [spatial_groups[idx] for idx in relevant_indices]
    else:
        groups_to_process = spatial_groups

    for group in groups_to_process:
        cat1_sources = [s for s in group if s['catalog_id'] == cat1_id]
        cat2_sources = [s for s in group if s['catalog_id'] == cat2_id]
        if not cat1_sources or not cat2_sources:
            continue

        # Random sampling for large groups to prevent computational explosion
        max_pairs = 10000  # Configurable
        total_pairs = len(cat1_sources) * len(cat2_sources)

        if total_pairs > max_pairs:
            # Random objects approach - sample objects first, then take all their pairs
            sample_size_cat1 = min(int(max_pairs**0.5), len(cat1_sources))  # √10k = 100
            sample_size_cat2 = min(int(max_pairs**0.5), len(cat2_sources))  # √10k = 100

            # Randomly sample objects from each catalog
            sampled_cat1 = random.sample(cat1_sources, sample_size_cat1)
            sampled_cat2 = random.sample(cat2_sources, sample_size_cat2)

            # Process all pairs between sampled objects
            for src1 in sampled_cat1:
                for src2 in sampled_cat2:
                    mag_pair = extract_magnitude_pair(src1, src2, cat1_id, cat2_id, config)
                    if mag_pair:
                        q_data.append(mag_pair)
        else:
            # Process all pairs for small groups (existing code)
            for src1 in cat1_sources:
                for src2 in cat2_sources:
                    mag_pair = extract_magnitude_pair(src1, src2, cat1_id, cat2_id, config)
                    if mag_pair:
                        q_data.append(mag_pair)

    if not q_data:
        return None

    # Build 2D histogram
    q_array = np.array(q_data)
    n_bins = min(50, max(10, int(np.sqrt(len(q_data)))))

    col1_min, col1_max = q_array[:, 0].min(), q_array[:, 0].max()
    col2_min, col2_max = q_array[:, 1].min(), q_array[:, 1].max()

    col1_bins = np.linspace(col1_min, col1_max, n_bins + 1)
    col2_bins = np.linspace(col2_min, col2_max, n_bins + 1)

    q_hist, _, _ = np.histogram2d(q_array[:, 0], q_array[:, 1],
                                bins=[col1_bins, col2_bins], density=True)

    return {
        'hist': q_hist,
        'col1_bins': col1_bins,
        'col2_bins': col2_bins,
        'n_samples': len(q_data)
    }

def build_magnitude_histogram(n_data, config, pair_key):
    """Build 2D magnitude histogram from magnitude pairs"""
    if not n_data:
        return None

    data_array = np.array(n_data)
    if data_array.ndim != 2 or data_array.shape[1] != 2:
        return None

    clean_data = data_array[np.isfinite(data_array).all(axis=1)]
    if len(clean_data) == 0:
        return None

    n_bins = min(50, max(10, int(np.sqrt(len(clean_data)))))

    def make_bins(values):
        vmin, vmax = values.min(), values.max()
        if vmin == vmax:
            return np.array([vmin - 0.1, vmax + 0.1])
        return np.linspace(vmin, vmax, n_bins + 1)

    col1_bins = make_bins(clean_data[:, 0])
    col2_bins = make_bins(clean_data[:, 1])

    try:
        hist, _, _ = np.histogram2d(clean_data[:, 0], clean_data[:, 1],
                                   bins=[col1_bins, col2_bins], density=True)
        return {
            'hist': hist,
            'col1_bins': col1_bins,
            'col2_bins': col2_bins,
            'n_samples': len(clean_data)
        }
    except (ValueError, TypeError, MemoryError) as e:
        print(f"Warning: Histogram building failed: {e}")
        return None

def compute_n_distribution_from_random_pairs(catalogs: List[pd.DataFrame], 
                                            pair_key: Tuple[int, int], 
                                            config: Dict, 
                                            max_random_pairs: int = 50000) -> Optional[Dict]:

    cat1_id, cat2_id = pair_key
    cat1_sources = catalogs[cat1_id]
    cat2_sources = catalogs[cat2_id]

    # Get minimum separation for random pairs (per-pair radius)
    angular_resolutions = config.get('angular_resolutions')
    search_radius_multiplier = config.get('search_radius_multiplier', 2.0)
    random_pair_separation_multiplier = config.get('random_pair_separation_multiplier', 2.5)
    sigma_1 = angular_resolutions[cat1_id] if cat1_id < len(angular_resolutions) else 1.0
    sigma_2 = angular_resolutions[cat2_id] if cat2_id < len(angular_resolutions) else 1.0
    search_radius_arcsec = search_radius_multiplier * math.sqrt(sigma_1**2 + sigma_2**2)
    min_separation = random_pair_separation_multiplier * search_radius_arcsec

    print(f"  Generating {max_random_pairs} random pairs")
    print(f"  Minimum separation: {min_separation:.1f} arcsec")

    # Pre-calculate sizes
    cat1_size = len(cat1_sources)
    cat2_size = len(cat2_sources)
    if cat1_size == 0 or cat2_size == 0:
        print(f"  Warning: Empty catalog (cat1: {cat1_size}, cat2: {cat2_size})")
        return None

    n_data = [] # random pair generation
    batch_size = min(10000, max_random_pairs * 3)  # Oversample for filtering
    total_generated = 0

    while len(n_data) < max_random_pairs and total_generated < max_random_pairs * 10:
        # Generate random indices in batch
        cat1_indices = np.random.choice(cat1_size, batch_size, replace=True)
        cat2_indices = np.random.choice(cat2_size, batch_size, replace=True)

        # Extract coordinates in batch
        cat1_coords = cat1_sources.iloc[cat1_indices][['ra', 'dec']].values
        cat2_coords = cat2_sources.iloc[cat2_indices][['ra', 'dec']].values

        separations = angular_separation(cat1_coords[:, 0], cat1_coords[:, 1],
                                         cat2_coords[:, 0], cat2_coords[:, 1])

        # Filter by minimum separation
        valid_mask = separations > min_separation
        valid_indices = np.where(valid_mask)[0]

        # FIXED 2025-11-29: Vectorized batch processing (10-20× faster)
        # Limit to max_random_pairs to avoid over-processing
        num_to_process = min(len(valid_indices), max_random_pairs - len(n_data))
        if num_to_process == 0:
            break

        valid_indices = valid_indices[:num_to_process]

        # Batch extract DataFrame rows (much faster than individual iloc)
        valid_cat1_indices = cat1_indices[valid_indices]
        valid_cat2_indices = cat2_indices[valid_indices]

        src1_batch = cat1_sources.iloc[valid_cat1_indices]
        src2_batch = cat2_sources.iloc[valid_cat2_indices]

        # Vectorized magnitude extraction for each column pair
        mag_cols1 = config['magnitude_columns'][cat1_id]
        mag_cols2 = config['magnitude_columns'][cat2_id]

        # Reset index to avoid indexing issues with .loc
        src1_batch_reset = src1_batch.reset_index(drop=True)
        src2_batch_reset = src2_batch.reset_index(drop=True)

        # Extract first valid magnitude pair for each source pair (vectorized)
        for col1 in mag_cols1:
            for col2 in mag_cols2:
                if col1 in src1_batch_reset.columns and col2 in src2_batch_reset.columns:
                    # Vectorized: find pairs where both magnitudes are valid
                    both_valid = src1_batch_reset[col1].notna() & src2_batch_reset[col2].notna()

                    if both_valid.any():
                        # Extract valid magnitude pairs using boolean indexing
                        mags1 = src1_batch_reset.loc[both_valid, col1].values
                        mags2 = src2_batch_reset.loc[both_valid, col2].values

                        # Store as tuples
                        for m1, m2 in zip(mags1, mags2):
                            if np.isfinite(m1) and np.isfinite(m2):
                                n_data.append((m1, m2))

                                if len(n_data) >= max_random_pairs:
                                    break

                if len(n_data) >= max_random_pairs:
                    break

            if len(n_data) >= max_random_pairs:
                break

        total_generated += batch_size

        if total_generated % (batch_size * 5) == 0: # Progress update
            print(f"    Generated {len(n_data)}/{max_random_pairs} valid pairs ({total_generated} total attempts)")

    if len(n_data) == 0:
        print(f"  Warning: No valid random pairs found for catalogs {cat1_id}-{cat2_id}")
        return None

    print(f"  Generated {len(n_data)} random pairs for n(m) distribution")

    # Build histogram from collected data
    return build_magnitude_histogram(n_data, config, pair_key)

def precompute_all_photometric_distributions(catalogs: List[pd.DataFrame], config: Dict, spatial_groups: List[List[Dict]]) -> Dict:
    """Pre-compute q(m) and n(m) using efficient total-q approach"""
    distributions = {'q': {}, 'n': {}}
    N = len(catalogs)
    total_pairs = N * (N - 1) // 2

    if total_pairs == 0:
        return distributions

    print("Computing photometric distributions using q(m) from matches and n(m) from random pairs...")
    print("Pre-indexing spatial groups by catalog pairs...")
    catalog_pair_index = preindex_spatial_groups_by_catalog_pairs(spatial_groups)
    catalog_pairs = [(i, j) for i in range(N) for j in range(i+1, N)]

    for cat1_id, cat2_id in tqdm(catalog_pairs, desc="Computing photometric distributions"):
        # Compute q(m) from spatial matches (using pre-built index)
        q_dist = compute_q_distribution_from_matches(spatial_groups, cat1_id, cat2_id, config, catalog_pair_index)

        # Compute n(m) from actual random pairs 
        pair_key = (cat1_id, cat2_id)
        n_dist = compute_n_distribution_from_random_pairs(catalogs, pair_key, config)

        distributions['q'][pair_key] = q_dist
        distributions['n'][pair_key] = n_dist

    print(f"Completed photometric distribution computation for {len(catalog_pairs)} pairs")
    return distributions


def evaluate_histogram_probability(mag_measurements: Tuple, distribution: Dict) -> float:
    """
    Evaluate probability from histogram distribution
    """

    val1, val2 = mag_measurements

    # Find which bin the point falls into
    col1_idx = np.searchsorted(distribution['col1_bins'], val1) - 1
    col2_idx = np.searchsorted(distribution['col2_bins'], val2) - 1

    # Check bounds
    if (0 <= col1_idx < len(distribution['col1_bins'])-1 and
        0 <= col2_idx < len(distribution['col2_bins'])-1):

        # Return histogram value (probability density)
        return distribution['hist'][col1_idx, col2_idx]
    else:
        return 1e-10  # Small value for out-of-bounds


def extract_magnitude_pair(src1: Dict, src2: Dict, cat1_id: int, cat2_id: int, config: Dict) -> Tuple:
    """
    Extract magnitude measurements from two sources for LR calculation
    """
    # Ensure consistent ordering (smaller catalog_id first)
    if cat1_id > cat2_id:
        src1, src2 = src2, src1
        cat1_id, cat2_id = cat2_id, cat1_id

    # Get magnitude columns for each catalog
    mag_cols1 = config['magnitude_columns'][cat1_id]
    mag_cols2 = config['magnitude_columns'][cat2_id]

    # Find first available measurement pair
    for col1 in mag_cols1:
        for col2 in mag_cols2:
            if col1 in src1 and col2 in src2:
                if pd.notna(src1[col1]) and pd.notna(src2[col2]):
                    return (src1[col1], src2[col2])

    return None


# ================== DIAGNOSTICS AND PLOTTING ================== 
def save_diagnostics_and_plots(config: Dict, photometric_distributions: Dict, 
                            spatial_groups: List[List[Dict]], catalogs: List[pd.DataFrame]):

    if not config.get('save_diagnostics', False) and not config.get('save_plots', False):
        return

    output_dir = Path(config['output_dir'])
    output_dir.mkdir(parents=True, exist_ok=True)
    diag_dir = output_dir / 'diagnostics'
    diag_dir.mkdir(parents=True, exist_ok=True)

    if config.get('save_diagnostics', False):
        save_diagnostic_logs(config, spatial_groups, catalogs, diag_dir)

    if config.get('save_plots', False):
        save_photometric_plots(photometric_distributions, diag_dir, config)

def save_diagnostic_logs(config: Dict, spatial_groups: List[List[Dict]], catalogs: List[pd.DataFrame], diag_dir: Path):

    # Group size statistics
    group_sizes = [len(group) for group in spatial_groups]
    multi_source_groups = [group for group in spatial_groups if len(group) >= 2]

    # Catalog statistics per group
    catalog_stats = {}
    for group in multi_source_groups:
        for source in group:
            cat_id = source['catalog_id']
            if cat_id not in catalog_stats:
                catalog_stats[cat_id] = []
            catalog_stats[cat_id].append(len(group))

    # Write diagnostics log
    diag_file = diag_dir / 'diagnostics.log'
    with open(diag_file, 'w') as f:
        f.write("LyRA v2.1 - Diagnostic Report\n")
        f.write("=" * 50 + "\n\n")

        f.write("CONFIGURATION:\n")
        f.write(f"  Search radius multiplier: {config['search_radius_multiplier']}\n")
        f.write(f"  Angular resolutions: {config.get('angular_resolutions', 'Not set')}\n")
        f.write(f"  HEALPix nside: {config['healpix_nside']}\n")
        f.write(f"  Number of catalogs: {len(catalogs)}\n")
        f.write(f"  Total sources: {sum(len(cat) for cat in catalogs)}\n\n")

        f.write("SPATIAL GROUP STATISTICS:\n")
        f.write(f"  Total groups: {len(spatial_groups)}\n")
        f.write(f"  Multi-source groups: {len(multi_source_groups)}\n")
        f.write(f"  Single-source groups: {len(spatial_groups) - len(multi_source_groups)}\n")
        f.write(f"  Average group size: {np.mean(group_sizes):.2f}\n")
        f.write(f"  Median group size: {np.median(group_sizes):.1f}\n")
        f.write(f"  Max group size: {np.max(group_sizes)}\n")
        f.write(f"  Min group size: {np.min(group_sizes)}\n\n")

        f.write("GROUP SIZE DISTRIBUTION:\n")
        size_bins = [1, 2, 5, 10, 20, 50, 100, 500, float('inf')]
        size_labels = ['1', '2-4', '5-9', '10-19', '20-49', '50-99', '100-499', '500+']

        for i, (bin_start, bin_end, label) in enumerate(zip(size_bins[:-1], size_bins[1:], size_labels)):
            count = sum(1 for size in group_sizes if bin_start <= size < bin_end)
            percentage = count / len(group_sizes) * 100
            f.write(f"  {label}: {count} groups ({percentage:.1f}%)\n")
        f.write("\n")
 
        f.write("PER-CATALOG STATISTICS:\n")
        for cat_id, catalog in enumerate(catalogs):
            f.write(f"  Catalog {cat_id}:\n")
            f.write(f"    Total sources: {len(catalog)}\n")
            if cat_id in catalog_stats:
                groups_with_cat = len(catalog_stats[cat_id])
                avg_group_size = np.mean(catalog_stats[cat_id])
                f.write(f"    Groups containing this catalog: {groups_with_cat}\n")
                f.write(f"    Average group size: {avg_group_size:.2f}\n")
            f.write("\n")

    print(f"Saved diagnostics to {diag_file}")
def _plot_magnitude_distribution(dist, cat1_id, cat2_id, dist_type, diag_dir):
    """Plot 2D magnitude distribution with marginal histograms"""
    cmap_name = 'viridis' if dist_type == 'q' else 'plasma'
    title_prefix = 'q(m) - Matched' if dist_type == 'q' else 'n(m) - Unmatched'

    fig = plt.figure(figsize=(12, 10))
    gs = fig.add_gridspec(3, 3, width_ratios=[1, 4, 0.2],
                         height_ratios=[1, 4, 0.2], hspace=0.2, wspace=0.2)

    ax_main = fig.add_subplot(gs[1, 1])
    im = ax_main.imshow(dist['hist'], origin='lower', aspect='auto', cmap=cmap_name,
                       extent=[dist['col1_bins'][0], dist['col1_bins'][-1],
                              dist['col2_bins'][0], dist['col2_bins'][-1]])

    cmap_obj = matplotlib.colormaps[cmap_name]
    min_color = cmap_obj(0.0)

    xlabel = f"Catalog {cat1_id} Magnitude"
    ylabel = f"Catalog {cat2_id} Magnitude"
    if any(val < 0 for val in dist['col1_bins']):
        xlabel += ' (log scale for <1 values)'
    if any(val < 0 for val in dist['col2_bins']):
        ylabel += ' (log scale for <1 values)'
    ax_main.set_xlabel(xlabel)
    ax_main.set_ylabel(ylabel)

    # Top marginal
    ax_top = fig.add_subplot(gs[0, 1], sharex=ax_main)
    col1_marginal = np.sum(dist['hist'], axis=0)
    bin_centers = (dist['col1_bins'][:-1] + dist['col1_bins'][1:]) / 2
    ax_top.bar(bin_centers, col1_marginal, width=np.diff(dist['col1_bins']),
              alpha=0.7, color=min_color, edgecolor='black', linewidth=0.5)
    ax_top.set_ylabel('Marginal\nDensity')
    ax_top.tick_params(axis='x', labelbottom=False)

    # Left marginal
    ax_left = fig.add_subplot(gs[1, 0], sharey=ax_main)
    col2_marginal = np.sum(dist['hist'], axis=1)
    bin_centers = (dist['col2_bins'][:-1] + dist['col2_bins'][1:]) / 2
    ax_left.barh(bin_centers, col2_marginal, height=np.diff(dist['col2_bins']),
                alpha=0.7, color=min_color, edgecolor='black', linewidth=0.5)
    ax_left.set_xlabel('Marginal\nDensity')
    ax_left.tick_params(axis='y', labelleft=False)
    ax_left.invert_xaxis()

    ax_cbar = fig.add_subplot(gs[1, 2])
    plt.colorbar(im, cax=ax_cbar, label='Probability Density')

    fig.suptitle(f'{title_prefix} Sources: Catalog {cat1_id} vs {cat2_id}\nN={dist["n_samples"]} pairs',
                fontsize=14, y=0.95)
    plt.savefig(diag_dir / f'{dist_type}_distribution_cats_{cat1_id}_{cat2_id}.png',
               dpi=150, bbox_inches='tight')
    plt.close()

def save_photometric_plots(photometric_distributions: Dict, diag_dir: Path, config: Dict):
    """Save individual q(m) and n(m) distribution plots with 1D marginal histograms"""

    if not photometric_distributions or not photometric_distributions.get('q'):
        print("No photometric distributions to plot")
        return

    # Create individual plots for each catalog pair
    for pair_key, q_dist in photometric_distributions['q'].items():
        if q_dist is None or q_dist.get('n_samples', 0) == 0:
            print(f"Skipping empty distribution for catalogs {pair_key}")
            continue

        cat1_id, cat2_id = pair_key
        n_dist = photometric_distributions['n'][pair_key]

        _plot_magnitude_distribution(q_dist, cat1_id, cat2_id, 'q', diag_dir)

        if n_dist is not None and n_dist.get('n_samples', 0) > 0:
            _plot_magnitude_distribution(n_dist, cat1_id, cat2_id, 'n', diag_dir)


# ================== OUTPUT GENERATION ==================

def round_for_json(values: List, decimals: int = 6) -> List:
    """
    Round numeric values for JSON serialization to save space.
    Preserves None values as None (will become null in JSON).

    Args:
        values: List of values (floats, ints, or None)
        decimals: Number of decimal places to round to (default: 6)

    Returns:
        List with floats rounded to specified decimals
    """
    result = []
    for v in values:
        if v is None:
            result.append(None)
        elif isinstance(v, float):
            result.append(round(v, decimals))
        else:
            result.append(v)
    return result


def compute_flux_weighted_average(values: List[float], errors: List[float], origins: List[int],
                                   fallback: str, catalog_weights: List[float],
                                   pos_errors: Dict[int, float], is_magnitude: bool = True) -> float:
    """
    Compute weighted average of magnitude/flux values.

    For magnitudes: Convert to flux space, average, convert back (Option A)
    Weighting: Use errors if available, else fallback scheme (Option C)

    Args:
        values: List of magnitude or flux values
        errors: List of errors (can contain None)
        origins: List of catalog IDs corresponding to values
        fallback: Weighting fallback scheme ('equal', 'position_error', 'catalog_weights')
        catalog_weights: Per-catalog weights (0-1 scale)
        pos_errors: Dict mapping catalog_id to position error
        is_magnitude: If True, treat as magnitude (10^(-0.4*v) space); if False, treat as log10(flux) (10^v space)

    Returns:
        Weighted average value
    """
    if not values:
        return None

    if len(values) == 1:
        return values[0]

    values = np.array(values, dtype=float)

    # BUG #2 FIX: Filter out non-finite values (NaN, Inf) before calculations
    finite_mask = np.isfinite(values)
    if not np.any(finite_mask):
        return None  # All values are NaN/Inf

    if not np.all(finite_mask):
        # Filter values, errors, and origins to keep only finite entries
        values = values[finite_mask]
        if errors:
            errors = [errors[i] for i in range(len(errors)) if finite_mask[i]]
        if origins:
            origins = [origins[i] for i in range(len(origins)) if finite_mask[i]]

    # After filtering, check if only one value remains
    if len(values) == 1:
        return float(values[0])

    # Determine weights
    weights = np.ones(len(values))
    has_errors = errors and any(e is not None for e in errors)

    if has_errors:
        # Use inverse variance weighting where errors are available
        for i, err in enumerate(errors):
            if err is not None and err > 0:
                weights[i] = 1.0 / (err ** 2)
            else:
                # Fallback for this particular value
                if fallback == 'position_error' and origins[i] in pos_errors:
                    pos_err = pos_errors[origins[i]]
                    weights[i] = 1.0 / max(pos_err ** 2, 1e-10)
                elif fallback == 'catalog_weights' and origins[i] < len(catalog_weights):
                    weights[i] = catalog_weights[origins[i]]
                # else: keep weight = 1 (equal)
    else:
        # No errors available, use fallback for all
        if fallback == 'position_error':
            for i, cat_id in enumerate(origins):
                if cat_id in pos_errors:
                    pos_err = pos_errors[cat_id]
                    weights[i] = 1.0 / max(pos_err ** 2, 1e-10)
        elif fallback == 'catalog_weights':
            for i, cat_id in enumerate(origins):
                if cat_id < len(catalog_weights):
                    weights[i] = catalog_weights[cat_id]
        # else: equal weights (already set to 1)

    # Normalize weights (guard against zero sum)
    sum_weights = np.sum(weights)
    if sum_weights == 0:
        weights = np.ones(len(values)) / len(values)
    else:
        weights = weights / sum_weights

    if is_magnitude:
        # Average in flux space: convert mag to flux, average, convert back
        # Clip extreme magnitudes to avoid overflow/underflow
        values_clipped = np.clip(values, -10, 50)
        fluxes = 10 ** (-0.4 * values_clipped)
        avg_flux = np.sum(weights * fluxes)
        if avg_flux <= 0:
            return None
        avg_mag = -2.5 * np.log10(avg_flux)
        return float(avg_mag)
    else:
        # Log10(flux) values: convert to linear flux, average, return log10
        fluxes = 10 ** values
        avg_flux = np.sum(weights * fluxes)
        if avg_flux <= 0:
            return None
        return float(np.log10(avg_flux))


def assign_quality_tier(posterior: float, n_way: int) -> str:
    """
    Assign quality tier based on posterior probability and number of catalogs matched.

    Tiers:
        SECURE:   posterior >= 0.9 OR (posterior >= 0.5 AND n_way >= 3)
        RELIABLE: posterior >= 0.5 OR (posterior >= 0.1 AND n_way >= 3)
        POSSIBLE: posterior >= 0.1 AND n_way = 2

    Returns:
        str: Quality tier label ("SECURE", "RELIABLE", "POSSIBLE") or None
    """
    if posterior is None or n_way < 2:
        return None

    if posterior >= 0.9 or (posterior >= 0.5 and n_way >= 3):
        return "SECURE"
    elif posterior >= 0.5 or (posterior >= 0.1 and n_way >= 3):
        return "RELIABLE"
    else:
        # posterior >= 0.1 AND n_way = 2
        return "POSSIBLE"



def create_unified_catalog(matches: List[Dict], unmatched_sources: List[Dict], config: Dict,
                           close_call_set: set = None, real_id_map: dict = None,
                           log10_converted_columns: set = None) -> pd.DataFrame:
    """
    Create single unified catalog with all objects.

    New features for 100+ catalog scalability:
    - Weighted mean for primary ra/dec/pos_error
    - ra_all/dec_all as JSON arrays (ordered by origin)
    - Same-name magnitude columns consolidated as JSON arrays
    - Averaged mag/flux columns with configurable weighting
    - Quality tiers for matched sources (SECURE/RELIABLE/POSSIBLE)
    - Close-call flagging for unmatched sources (UNSURE tier)

    Args:
        matches: List of matched source dictionaries
        unmatched_sources: List of unmatched source dictionaries
        config: Configuration dictionary
        close_call_set: Optional set of (catalog_id, source_id) tuples for sources with rejected matches
    """
    if close_call_set is None:
        close_call_set = set()
    unified_rows = []
    n_catalogs = len(config['catalog_files'])

    # Get output columns configuration
    output_columns = config.get('output_columns', config['magnitude_columns'])
    output_column_errors = config.get('output_column_errors', [[] for _ in range(n_catalogs)])
    averaging_fallback = config.get('averaging_fallback', 'equal')
    catalog_weights = config.get('catalog_averaging_weights', [1.0] * n_catalogs)

    # Build mapping: column_name -> list of catalog IDs that have this column
    col_to_catalogs = {}
    for cat_id, cols in enumerate(output_columns):
        for col in cols:
            if col not in col_to_catalogs:
                col_to_catalogs[col] = []
            col_to_catalogs[col].append(cat_id)
    # Set version for O(1) membership test in unmatched source loop (list is O(n_catalogs))
    col_to_catalogs_set = {col: set(cat_ids) for col, cat_ids in col_to_catalogs.items()}

    # Build mapping: (column_name, catalog_id) -> error_column_name
    col_error_mapping = {}
    for cat_id, (cols, err_cols) in enumerate(zip(output_columns, output_column_errors)):
        for i, col in enumerate(cols):
            if i < len(err_cols) and err_cols[i]:
                col_error_mapping[(col, cat_id)] = err_cols[i]

    # Columns actually converted to log10 at load time
    log10_columns = log10_converted_columns or set()

    # Process cross-catalog matches
    for i, match in enumerate(matches):
        object_id = f"LYRA_{i+1:06d}"
        sources = match['sources']

        # Sort sources by catalog_id for consistent ordering
        # Cast to int to handle potential type inconsistencies (numpy.int64, str, etc.)
        sources_sorted = sorted(sources, key=lambda s: int(s['catalog_id']))

        # Calculate weighted mean position (inverse variance weighting)
        ras = np.array([s['ra'] for s in sources_sorted])
        decs = np.array([s['dec'] for s in sources_sorted])
        pos_errors = np.array([s['pos_error'] for s in sources_sorted])

        # Guard against zero/inf position errors
        pos_errors_safe = np.clip(pos_errors, 1e-10, 1e10)
        weights = 1.0 / (pos_errors_safe ** 2)
        sum_weights = np.sum(weights)

        if sum_weights == 0 or not np.isfinite(sum_weights):
            # Fallback to circular mean (handles 0°/360° wraparound)
            ra_wmean = float(np.degrees(np.arctan2(np.mean(np.sin(np.radians(ras))), np.mean(np.cos(np.radians(ras))))) % 360)
            dec_wmean = float(np.mean(decs))
            pos_error_wmean = float(np.mean(pos_errors))
        else:
            # RA weighted mean: cos²(dec) metric correction + circular mean for 0°/360° wraparound
            cos2_dec = np.cos(np.radians(decs))**2
            ra_eff_weights = weights * cos2_dec
            sin_ras = np.sin(np.radians(ras))
            cos_ras = np.cos(np.radians(ras))
            ra_wmean = float(np.degrees(np.arctan2(np.sum(ra_eff_weights * sin_ras), np.sum(ra_eff_weights * cos_ras))) % 360)
            dec_wmean = float(np.sum(weights * decs) / sum_weights)
            pos_error_wmean = float(1.0 / np.sqrt(sum_weights))

        # Build origin, coordinate, and source_id arrays (ordered by catalog_id)
        origin = [int(s['catalog_id']) for s in sources_sorted]
        ra_all = [float(s['ra']) for s in sources_sorted]
        dec_all = [float(s['dec']) for s in sources_sorted]
        if real_id_map is not None:
            source_id_all = [real_id_map.get((int(s['catalog_id']), int(s['source_id'])), str(int(s['source_id']))) for s in sources_sorted]
        else:
            source_id_all = [int(s['source_id']) for s in sources_sorted]

        # Assign quality tier from the conflict-set relative probability
        # (Option B'). Falls back to posterior_probability only if the field is
        # absent, e.g. when reading a catalog produced before this change.
        posterior = match.get('relative_probability',
                              match.get('posterior_probability'))
        n_way = match['n_catalogs']
        quality_tier = assign_quality_tier(posterior, n_way)

        # Base object information
        row = {
            'source_name': object_id,
            'ra': ra_wmean,
            'dec': dec_wmean,
            'pos_error': pos_error_wmean,
            'ra_all': json.dumps(round_for_json(ra_all)),
            'dec_all': json.dumps(round_for_json(dec_all)),
            'n_catalogs': match['n_catalogs'],
            'max_separation_arcsec': match.get('max_separation', 0.0),
            'bayes_factor': match.get('B_total'),
            'posterior_prob': match.get('posterior_probability'),
            'relative_prob': match.get('relative_probability',
                                       match.get('posterior_probability')),
            'positional_bf': match.get('B_pos'),
            'photometric_bf': match.get('B_phot'),
            'density_prior': match.get('prior'),
            'quality_tier': quality_tier,
            'rank': match.get('rank', 1),
            'group_id': match.get('group_id', -1),
            'globally_selected': match.get('globally_selected', True),
            'origin': json.dumps(origin),
            'source_id_all': json.dumps(source_id_all),
            # Domain-knowledge override traceability: which source IDs (if any)
            # were attached post-greedy by astrometric_coincidence_reattach.
            # NULL for normal matches; JSON list for matches with attached sources.
            'astrometric_coincidence_attached_sources': (
                json.dumps(match['astrometric_coincidence_attached_sources'])
                if match.get('astrometric_coincidence_attached_sources')
                else None
            ),
            # Consolidation provenance (added 2026-05-08): which sub-matches (if
            # any) were consumed into this match by the consolidation pass.
            # JSON list of {n_way, B_total, posterior_probability, source_ids} —
            # preserves the consumed sub-hypothesis's independent Bayesian
            # evidence so the merge is reversible / auditable downstream.
            'consumed_subhypothesis_evidence': (
                json.dumps(match['consumed_subhypothesis_evidence'])
                if match.get('consumed_subhypothesis_evidence')
                else None
            ),
        }

        # Build source lookup by catalog_id (normalize to int for consistent key types)
        source_by_cat = {int(s['catalog_id']): s for s in sources}
        pos_errors_dict = {int(s['catalog_id']): s['pos_error'] for s in sources}

        # Process output columns - consolidate same-name columns as JSON arrays
        for col_name, cat_ids_with_col in col_to_catalogs.items():
            values = []
            errors = []
            value_origins = []

            for cat_id in sorted(cat_ids_with_col):
                if cat_id in source_by_cat:
                    source = source_by_cat[cat_id]
                    val = source.get(col_name)

                    # Always add to origin if catalog participates in match and has this column
                    value_origins.append(int(cat_id))

                    # Add value (or None if missing/NaN) - keeps arrays aligned
                    if val is not None and not (isinstance(val, float) and np.isnan(val)):
                        values.append(float(val))

                        # Get error value if available
                        err_col_name = col_error_mapping.get((col_name, cat_id))
                        if err_col_name:
                            # Error column name is used directly (as specified in config)
                            err_val = source.get(err_col_name)
                            if err_val is not None and not (isinstance(err_val, float) and np.isnan(err_val)):
                                errors.append(float(err_val))
                            else:
                                errors.append(None)
                        else:
                            errors.append(None)
                    else:
                        # Value is missing for this source - append None to keep alignment
                        values.append(None)
                        errors.append(None)

            if value_origins:
                # Store as JSON array (round floats to 6 decimals)
                row[col_name] = json.dumps(round_for_json(values))
                row[f'{col_name}_origin'] = json.dumps(value_origins)

                # Calculate weighted average (filter out None values)
                valid_indices = [i for i, v in enumerate(values) if v is not None]
                if valid_indices:
                    valid_values = [values[i] for i in valid_indices]
                    valid_errors = [errors[i] for i in valid_indices]
                    valid_origins = [value_origins[i] for i in valid_indices]

                    is_magnitude = col_name not in log10_columns
                    avg_value = compute_flux_weighted_average(
                        valid_values, valid_errors, valid_origins,
                        averaging_fallback, catalog_weights, pos_errors_dict,
                        is_magnitude=is_magnitude
                    )
                    # Round to 6 decimals for consistency
                    row[f'{col_name}_avg'] = round(avg_value, 6) if avg_value is not None else None
                else:
                    row[f'{col_name}_avg'] = None

        unified_rows.append(row)

    # Process unmatched sources
    for i, source in enumerate(unmatched_sources):
        object_id = f"LYRA_U_{i+1:06d}"
        cat_id = int(source['catalog_id'])

        # Check for close-call matches (source had rejected hypotheses)
        source_id = source.get('source_id', source.get('original_index', -1))
        if source_id is not None:
            source_id = int(source_id)
        has_rejected_match = (cat_id, source_id) in close_call_set

        # Single source: weighted mean = source itself
        row = {
            'source_name': object_id,
            'ra': float(source['ra']),
            'dec': float(source['dec']),
            'pos_error': float(source['pos_error']),
            'ra_all': json.dumps([round(float(source['ra']), 6)]),
            'dec_all': json.dumps([round(float(source['dec']), 6)]),
            'n_catalogs': 1,
            'max_separation_arcsec': 0.0,
            'bayes_factor': None,
            'posterior_prob': None,
            'relative_prob': None,
            'positional_bf': None,
            'photometric_bf': None,
            'density_prior': None,
            'quality_tier': 'UNSURE' if has_rejected_match else None,
            'rank': 1,
            'group_id': -1,  # Unmatched source has no group
            'globally_selected': True,
            'origin': json.dumps([cat_id]),
            'source_id_all': json.dumps([real_id_map.get((cat_id, int(source.get('source_id', source.get('original_index', -1)))), str(int(source.get('source_id', source.get('original_index', -1))))) if real_id_map is not None else int(source.get('source_id', source.get('original_index', -1)))]),
        }

        # Process output columns for single source
        for col_name, cat_ids_with_col in col_to_catalogs_set.items():
            if cat_id in cat_ids_with_col:
                val = source.get(col_name)
                if val is not None and not (isinstance(val, float) and np.isnan(val)):
                    row[col_name] = json.dumps([round(float(val), 6)])
                    row[f'{col_name}_origin'] = json.dumps([cat_id])
                    row[f'{col_name}_avg'] = round(float(val), 6)

        unified_rows.append(row)

    return pd.DataFrame(unified_rows)


def save_results(unified_catalog: pd.DataFrame, n_hypotheses: int, config: Dict, log_conversions: List[str] = None, n_floored: int = 0):
    """Save unified catalog (Parquet primary, optional CSV).

    Note: all_hypotheses.parquet is now written during matching (streamed in chunks)
    to avoid holding 105M+ dicts and a DataFrame simultaneously in RAM.
    """
    output_dir = Path(config['output_dir'])
    output_dir.mkdir(parents=True, exist_ok=True)

    export_csv = config.get('export_csv', True)

    # Save main unified catalog (Parquet primary)
    catalog_parquet = output_dir / 'lyra_catalog.parquet'
    unified_catalog.to_parquet(catalog_parquet, index=False)
    print(f"Saved {len(unified_catalog)} objects to {catalog_parquet}")

    # Optional CSV export
    if export_csv:
        catalog_csv = output_dir / 'lyra_catalog.csv'
        unified_catalog.to_csv(catalog_csv, index=False)
        print(f"Saved CSV copy to {catalog_csv}")

    # Optional CSV export for hypotheses — read back from parquet if needed
    hypotheses_parquet = output_dir / 'all_hypotheses.parquet'
    if hypotheses_parquet.exists():
        export_hypotheses_csv = config.get('export_hypotheses_csv', export_csv)
        if export_hypotheses_csv:
            hypotheses_csv = output_dir / 'all_hypotheses.csv'
            # Read and convert in chunks to avoid OOM
            pf = pq.ParquetFile(str(hypotheses_parquet))
            first_chunk = True
            for batch in pf.iter_batches(batch_size=500_000):
                chunk_df = batch.to_pandas()
                chunk_df.to_csv(hypotheses_csv, index=False, mode='w' if first_chunk else 'a',
                                header=first_chunk)
                first_chunk = False
            print(f"Saved CSV copy to {hypotheses_csv}")
        elif export_csv:
            print(f"Skipped all_hypotheses.csv (export_hypotheses_csv: false) — use parquet")

    # Save summary
    n_matches = len(unified_catalog[unified_catalog['n_catalogs'] > 1])
    n_isolated = len(unified_catalog[unified_catalog['n_catalogs'] == 1])

    log_file = output_dir / 'execution_log.txt'
    with open(log_file, 'w') as f:
        f.write(f"LyRA v2.1 Execution Log\n========================\n\n")
        f.write(f"Total objects: {len(unified_catalog)}\n")
        f.write(f"Cross-catalog matches: {n_matches}\n")
        f.write(f"Isolated sources: {n_isolated}\n")
        f.write(f"Match rate: {n_matches/len(unified_catalog)*100:.1f}%\n")
        if n_hypotheses > 0:
            f.write(f"Total hypotheses generated: {n_hypotheses}\n")
        f.write(f"Sub-mas safety-net floor fired: {n_floored} hypotheses\n")
        if log_conversions:
          f.write(f"\nMagnitude Log Conversions:\n")
          for conversion in log_conversions:
              f.write(f"  {conversion}\n")

    print(f"Saved execution log to {log_file}")


# ================== MAIN PIPELINE ================== 

def run_lyra_pipeline(config: Dict) -> pd.DataFrame:
    """Run complete LyRA matching pipeline"""
    print(f"\n{'='*60}")
    print(f"LyRA v2.1 - Bayesian Multi-Catalog Matching")
    print(f"{'='*60}")
    
    start_time = time.time()
    source_dtype = create_source_dtype(config)

    # Reproducibility: seed the PARENT-process RNG before any sampling. The worker
    # path (_generate_hypotheses_all_catalogs) already re-seeds per call, but the
    # parent's q(m)/n(m) photometric sampling (random.sample / np.random.choice in
    # Step 5) ran unseeded → ±1-2 run-to-run match drift. Seeding here makes those
    # draws deterministic so two runs on identical input give identical results.
    if 'random_seed' in config:
        random.seed(config['random_seed'])
        np.random.seed(config['random_seed'])

    # Prior completeness f_S (must be set before the worker pool copies config)
    load_prior_completeness_table(config)

    # Step 1: Load catalogs
    print("\n1. Loading catalogs...")
    catalogs, log_conversions, log10_converted_columns = load_catalogs(config)
    print(f"Catalog loaded ✅")

    # Step 1b: adaptive local densities for the prior (density_estimator 'split', 2026-11-29).
    # Written to output_dir for Stage 4.5 (estimate_prior_completeness.py), which must use the
    # same densities, and handed to the workers through shared_data_dir below.
    local_density = None
    if config.get('density_estimator', 'pixel') == 'split':
        print("\n1b. Computing split-test local densities...")
        local_density = compute_split_local_densities(catalogs, config)
        Path(config['output_dir']).mkdir(parents=True, exist_ok=True)
        flat_ld, offs_ld = local_density
        cat_ld = np.repeat(np.arange(len(offs_ld) - 1), np.diff(offs_ld))
        pq.write_table(pa.table({'catalog_id': cat_ld.astype(np.int32),
                                 'source_id': (np.arange(len(flat_ld)) - offs_ld[cat_ld]).astype(np.int64),
                                 'local_density': flat_ld}),
                       os.path.join(config['output_dir'], 'source_local_density.parquet'))
        del cat_ld

    # Build real_id lookup map if enabled: {(catalog_id, source_id): real_id_str}
    real_id_map = None
    if config.get('use_catalog_ids', False):
        real_id_map = {}
        for df in catalogs:
            cat_id = int(df['catalog_id'].iloc[0])
            if 'real_id' in df.columns:
                for src_id, real_id in zip(df['source_id'].values, df['real_id'].values):
                    real_id_map[(cat_id, int(src_id))] = real_id
        print(f"  Built real_id map for {len(real_id_map)} sources")

    # Step 2: Create HEALPix surface
    print("\n2. Creating HEALPix spatial index...")
    healpix_surface = create_healpix_surface(catalogs, config['healpix_nside'], config, source_dtype, config['n_cpus'])
    print(f"Organized sources into {len(healpix_surface)} HEALPix pixels ✅")

    # Step 3: Pre-compute pixel densities
    print("\n3. Pre-computing pixel densities...")
    pixel_densities, pixel_coverage = precompute_pixel_densities_and_coverage(healpix_surface, config)
    print(f"Computed densities for {len(pixel_densities)} pixels ✅")

    # Step 4: Create spatial groups
    print("\n4. Creating spatial groups...")
    spatial_groups = create_all_spatial_groups(healpix_surface, config)
    print(f"Created {len(spatial_groups)} spatial groups ✅")
    del healpix_surface  # Free before worker fork — no longer needed after spatial groups are built

    # Step 5: Pre-compute photometric distributions
    print("\n5. Pre-computing photometric distributions...")
    photometric_distributions = precompute_all_photometric_distributions(catalogs, config, spatial_groups)
    print(f"Built distributions for {len(photometric_distributions['q'])} catalog pairs ✅")
    save_diagnostics_and_plots(config, photometric_distributions, spatial_groups, catalogs)

    # Cache catalogs to temp parquet files — free ~20 GB before worker fork
    catalog_tmp_dir = tempfile.mkdtemp(prefix='lyra_catalogs_')
    catalog_tmp_paths = []
    for cat_idx, cat_df in enumerate(catalogs):
        tmp_path = os.path.join(catalog_tmp_dir, f'catalog_{cat_idx}.parquet')
        cat_df.to_parquet(tmp_path, index=False)
        catalog_tmp_paths.append(tmp_path)
    catalog_count = len(catalogs)
    del catalogs
    print(f"  Cached {catalog_count} catalogs to {catalog_tmp_dir} and freed RAM")

    # Serialize spatial groups to chunk files — free ~40-60 GB before worker fork
    group_chunk_dir = tempfile.mkdtemp(prefix='lyra_groups_')
    GROUP_CHUNK_SIZE = config.get('matching_chunk_size', 50000)
    group_chunk_paths = []
    n_total_groups = len(spatial_groups)
    for start in range(0, n_total_groups, GROUP_CHUNK_SIZE):
        end = min(start + GROUP_CHUNK_SIZE, n_total_groups)
        chunk = [(start + i, spatial_groups[start + i]) for i in range(end - start)]
        chunk_path = os.path.join(group_chunk_dir, f'chunk_{len(group_chunk_paths)}.pkl')
        with open(chunk_path, 'wb') as f:
            pickle.dump(chunk, f, protocol=4)
        group_chunk_paths.append(chunk_path)
    del spatial_groups
    if group_chunk_paths:
        del chunk
    print(f"  Serialized {n_total_groups} groups into {len(group_chunk_paths)} chunks → {group_chunk_dir}")

    # Write shared read-only data as mmap-backed binary blobs — one physical copy
    # in the kernel page cache, shared by all workers via PROT_READ mmap.
    # Replaces the per-worker pickle.load which duplicated ~10-12 GB × n_workers.
    shared_data_dir = tempfile.mkdtemp(prefix='lyra_shared_')
    n_catalogs_shared = len(config['catalog_files'])
    _write_pixel_map_mmap('pixel_densities', pixel_densities, n_catalogs_shared, shared_data_dir)
    _write_pixel_map_mmap('pixel_coverage',  pixel_coverage,  n_catalogs_shared, shared_data_dir)
    if local_density is not None:
        np.save(os.path.join(shared_data_dir, 'local_density_flat.npy'), local_density[0])
        np.save(os.path.join(shared_data_dir, 'local_density_offsets.npy'), local_density[1])
        del local_density
    _write_photometric_mmap(photometric_distributions, shared_data_dir)
    del photometric_distributions, pixel_densities, pixel_coverage
    gc.collect()
    print(f"  Wrote mmap-backed shared data to {shared_data_dir} and freed RAM")

    # Step 6: Bayesian matching (chunked — loads one chunk at a time)
    print("\n6. Running Bayesian matching...")
    close_call_set, bayesian_matches, n_hypotheses, n_floored = run_budavari_comprehensive_matching(
        group_chunk_paths, config, shared_data_dir, catalog_tmp_paths)
    # Clean up temp files
    shutil.rmtree(group_chunk_dir, ignore_errors=True)
    shutil.rmtree(shared_data_dir, ignore_errors=True)
    # Resolve overlapping sources from extent-limited grouping
    selected_matches = resolve_overlapping_matches(bayesian_matches)

    # Step 7: Collect unmatched sources — reload catalogs from temp cache
    print("\n7. Collecting unmatched sources...")
    catalogs = [pd.read_parquet(p) for p in catalog_tmp_paths]
    unmatched_sources = collect_unmatched_sources(catalogs, selected_matches)
    del catalogs  # Free reloaded catalogs
    # Clean up temp catalog cache
    shutil.rmtree(catalog_tmp_dir, ignore_errors=True)
    print(f"Found {len(unmatched_sources)} unmatched sources")

    # Step 7.5: Astrometric coincidence reattach (config-gated, default off).
    # Two-pass post-greedy domain-knowledge override:
    #   Pass 1 — Consolidation: small matches (n_catalogs ≤ k) are consumed
    #     into larger winning matches when sub-resolution coincidence criteria
    #     are met (Bucket B in audit terminology). Provenance recorded in
    #     `consumed_subhypothesis_evidence` on the winning match.
    #   Pass 2 — Orphan attach: unmatched sources are attached to winning
    #     matches using the same zone logic. IDs in
    #     `astrometric_coincidence_attached_sources` for traceability.
    # Pass 1 runs first so transient near-orphan small candidates get absorbed
    # before Pass 2's single-winner check (Bucket A1 side-effect).
    if config.get('astrometric_coincidence_reattach', False):
        print("\n7.5. Astrometric coincidence reattach...")
        n_matches_pre = len(selected_matches)
        n_unmatched_pre = len(unmatched_sources)
        selected_matches, unmatched_sources, n_attached, n_consumed = astrometric_coincidence_reattach(
            selected_matches,
            unmatched_sources,
            relaxed_threshold_arcsec=config['astrometric_coincidence_relaxed_threshold'],
            mahalanobis_threshold=config['astrometric_coincidence_mahalanobis_threshold'],
            consolidate_max_n_cats=config['astrometric_coincidence_consolidate_max_n_cats'],
        )
        print(f"  Pass 1 (consolidation): {n_consumed} small matches consumed into larger ones "
              f"(matches: {n_matches_pre} → {len(selected_matches)})")
        print(f"  Pass 2 (orphan attach): {n_attached} sources attached to existing matches "
              f"(unmatched: {n_unmatched_pre} → {len(unmatched_sources)})")

    # Step 8: Generate outputs
    print("\n8. Generating unified catalog...")
    # close_call_set was computed during global assignment (no separate scan needed)
    if close_call_set:
        print(f"  Found {len(close_call_set)} sources with rejected matches")
    unified_catalog = create_unified_catalog(selected_matches, unmatched_sources, config, close_call_set, real_id_map, log10_converted_columns)
    print(f"Created unified catalog with {len(unified_catalog)} objects")
    print("\nSaving results...")
    save_results(unified_catalog, n_hypotheses, config, log_conversions, n_floored)
    
    end_time = time.time()
    elapsed_time = end_time - start_time
    hours = int(elapsed_time // 3600)
    minutes = int((elapsed_time % 3600) // 60)
    seconds = elapsed_time % 60

    print(f"\n{'='*60}")
    print(f"Pipeline completed in {hours} hours {minutes} minutes and {seconds:.1f} seconds")
    print(f"Found {len(selected_matches)} matches across {len(config['catalog_files'])} catalogs")
    print(f"Results saved to: {config['output_dir']}")
    print(f"{'='*60}")
    
    return unified_catalog


def resolve_overlapping_matches(all_matches):
    """
    Resolve sources that appear in multiple groups by selecting best match.
    Safety net for boundary-buffered overlaps (solve_global_budavari_assignment
    handles within-group conflicts; this catches cross-pixel duplicates).
    Greedy: sort by posterior, accept match only if no source already used.
    """
    if not all_matches:
        return []

    # Sort all matches by posterior probability (highest first). Tie-break on the
    # sorted (catalog_id, source_id) set — a unique, run-independent identifier for
    # each match — so equal-posterior matches resolve in a fixed order rather than
    # by the non-deterministic worker-completion order of the input list.
    sorted_matches = sorted(
        all_matches,
        key=lambda m: (
            m.get('posterior_probability', 0),
            tuple(sorted((s['catalog_id'], s['source_id']) for s in m.get('sources', []))),
        ),
        reverse=True,
    )

    # Greedy selection: iterate matches, skip any that share a source with an accepted match
    unique_matches = []
    used_sources = set()

    for match in sorted_matches:
        match_sources = set(
            (source['catalog_id'], source['source_id'])
            for source in match.get('sources', [])
        )
        # Accept only if NO source in this match is already used
        if not (match_sources & used_sources):
            unique_matches.append(match)
            used_sources.update(match_sources)

    print(f"Deduplication: {len(all_matches)} -> {len(unique_matches)} matches")
    return unique_matches

# ================== READ COMMAND LINE ARGUMENTS AND START PIPELINE ==================

def main():
    parser = argparse.ArgumentParser(
        description='LyRA v2.1 - Bayesian Multi-Catalog Astronomical Source Matching',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=""" python lyra_main.py --help for more information."""
    )
    
    parser.add_argument('config', nargs='?', help='Configuration file path')
    args = parser.parse_args()
    
    if not args.config:
        parser.print_help()
        return
    
    if not os.path.exists(args.config):
        print(f"Error: Configuration file not found: {args.config}")
        sys.exit(1)
    
    # Load and validate configuration
    config = load_and_validate_config(args.config)
    # Display configuration and ask for confirmation
    if not display_detailed_config(config):
        print("Operation cancelled by user.")
        sys.exit(0)
    
    # Run pipeline
    try:
        unified_objects = run_lyra_pipeline(config)
    except Exception as e:
        traceback.print_exc()
        print(f"Error: {e}")
        sys.exit(1)

if __name__ == "__main__":
    main()