#!/usr/bin/python
"""
LyRA v2.1 - Bayesian Multi-Catalog Astronomical Source Matching
==============================================================
Usage: python lyra_main.py config.yaml
"""

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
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
from collections import defaultdict
from typing import List, Dict, Tuple, Optional, Union
from tqdm import tqdm
from concurrent.futures import ProcessPoolExecutor
import random
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.cluster.hierarchy import linkage, fcluster
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')
warnings.filterwarnings("ignore")


# ================== UTILITY FUNCTIONS ==================
def angular_separation(ra1, dec1, ra2, dec2):
    """Vectorized angular separation using astropy - handles scalars and arrays"""
    c1 = SkyCoord(ra=ra1 * u.deg, dec=dec1 * u.deg, frame='icrs')
    c2 = SkyCoord(ra=ra2 * u.deg, dec=dec2 * u.deg, frame='icrs')
    return c1.separation(c2).arcsecond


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

def precompute_separation_matrix(sources: List[Dict]) -> np.ndarray:
    """Pre-compute full pairwise separation matrix for fast lookups - VECTORIZED"""
    n = len(sources)

    # Extract all coordinates at once (vectorized)
    ras = np.array([s['ra'] for s in sources])
    decs = np.array([s['dec'] for s in sources])

    # Create single SkyCoord object for all sources
    coords = SkyCoord(ra=ras * u.deg, dec=decs * u.deg, frame='icrs')

    # Pre-allocate matrix
    sep_matrix = np.zeros((n, n), dtype=np.float32)

    # Vectorized separation calculation (1 astropy call per row instead of N²/2 calls)
    for i in range(n):
        # Single call to compute all separations from source i to all others
        seps = coords[i].separation(coords).arcsecond
        sep_matrix[i, :] = seps

    return sep_matrix


def estimate_B_pos_fast(hypothesis_sources: List[Dict], 
                        separation_matrix: np.ndarray = None,
                        all_sources: List[Dict] = None) -> float:
    """
    Fast B_pos approximation for hypothesis pruning using max separation.
    
    Supports two modes:
    - Matrix mode: Fast lookups using pre-computed separation_matrix
    - Streaming mode: Direct calculation for large groups (no matrix)
    """
    if len(hypothesis_sources) < 2:
        return 0.0

    # Calculate average position error
    avg_error = np.mean([s['pos_error'] for s in hypothesis_sources])
    if avg_error <= 0:
        return 0.0

    # Find maximum separation (mode-dependent)
    if separation_matrix is not None and all_sources is not None:
        # MATRIX MODE: Fast O(k²) lookup
        index_map = {(s['catalog_id'], s['source_id']): idx for idx, s in enumerate(all_sources)}
        try:
            indices = [index_map[(s['catalog_id'], s['source_id'])] for s in hypothesis_sources]
        except KeyError:
            return 0.0  # Source not found

        # Find max separation from matrix
        max_sep = 0.0
        for i in range(len(indices)):
            for j in range(i + 1, len(indices)):
                max_sep = max(max_sep, separation_matrix[indices[i], indices[j]])
    else:
        # STREAMING MODE: Direct calculation O(k²) angular_separation calls
        max_sep = 0.0
        for i in range(len(hypothesis_sources)):
            for j in range(i + 1, len(hypothesis_sources)):
                sep = angular_separation(
                    hypothesis_sources[i]['ra'], hypothesis_sources[i]['dec'],
                    hypothesis_sources[j]['ra'], hypothesis_sources[j]['dec']
                )
                max_sep = max(max_sep, sep)

    # Approximate B_pos using max separation
    estimate = np.exp(-max_sep**2 / (2 * max(avg_error**2, 1e-10)))
    return estimate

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

def write_catalog(df: pd.DataFrame, file_path: str):
    """Write catalog to file"""
    path = Path(file_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    
    if path.suffix.lower() == '.parquet':
        df.to_parquet(file_path, index=False)
    else:
        df.to_csv(file_path, index=False)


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
        config.setdefault('separation_matrix_threshold', 500)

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

        # Convert posterior_probability_threshold to float (YAML may parse 1e-50 as string)
        if 'posterior_probability_threshold' in config:
            config['posterior_probability_threshold'] = float(config['posterior_probability_threshold'])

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
        config.setdefault('max_n_way_match', 10)
        config.setdefault('knn_k_hypothesis_min', 4)
        config.setdefault('knn_k_hypothesis_max', 6)
        config.setdefault('adaptive_k_sigma_threshold', 2.0)
        config.setdefault('min_B_pos_improvement', 1.1)

        # Validate smart_catalog_selection_threshold
        smart_thresh = int(config.get('smart_catalog_selection_threshold', 6))
        config['smart_catalog_selection_threshold'] = smart_thresh
        if smart_thresh < 2 or smart_thresh > 50:
            raise ValueError(f"smart_catalog_selection_threshold must be 2-50, got {smart_thresh}")

        # Validate max_n_way_match
        max_n = int(config.get('max_n_way_match', 10))
        config['max_n_way_match'] = max_n
        if max_n < 2 or max_n > 20:
            raise ValueError(f"max_n_way_match must be 2-20, got {max_n}")

        # Validate adaptive k (BUG #11 FIX: bounds validation)
        k_min = int(config.get('knn_k_hypothesis_min', 4))
        k_max = int(config.get('knn_k_hypothesis_max', 6))
        if k_min < 1 or k_min > 100:
            raise ValueError(f"knn_k_hypothesis_min must be 1-100, got {k_min}")
        if k_max < 1 or k_max > 100:
            raise ValueError(f"knn_k_hypothesis_max must be 1-100, got {k_max}")
        config['knn_k_hypothesis_min'] = k_min
        config['knn_k_hypothesis_max'] = k_max
        if k_min > k_max:
            config['knn_k_hypothesis_min'], config['knn_k_hypothesis_max'] = k_max, k_min

        # Validate adaptive_k_sigma_threshold
        sigma_thresh = float(config.get('adaptive_k_sigma_threshold', 2.0))
        config['adaptive_k_sigma_threshold'] = sigma_thresh

        # Validate min_B_pos_improvement (hierarchical matching)
        min_improve = float(config.get('min_B_pos_improvement', 1.1))
        config['min_B_pos_improvement'] = min_improve
        if min_improve < 1.0 or min_improve > 10.0:
            raise ValueError(f"min_B_pos_improvement must be 1.0-10.0, got {min_improve}")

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
    print(f"  • Search radius multiplier: {config['search_radius_multiplier']}")
    print(f"  • Posterior probability threshold: {config['posterior_probability_threshold']}")
    print(f"  • CPU cores: {config['n_cpus']}")
    print(f"  • Min Bayes factor threshold: {config['min_bayes_factor_threshold']}")

    # Magnitude averaging settings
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
    print(f"  • Max n-way match: {config.get('max_n_way_match', 10)}")
    print(f"  • Adaptive K: {config.get('knn_k_hypothesis_min', 4)} (σ≤{config.get('adaptive_k_sigma_threshold', 2.0)}\") to {config.get('knn_k_hypothesis_max', 6)} (σ>{config.get('adaptive_k_sigma_threshold', 2.0)}\")")
    print(f"  • Min B_pos improvement: {config.get('min_B_pos_improvement', 1.1)} ({int((config.get('min_B_pos_improvement', 1.1)-1)*100)}%)")

    # Output settings
    print(f"\nOUTPUT:")
    print(f"  • Directory: {config['output_dir']}")
    print(f"  • Primary format: Parquet")
    print(f"  • Export CSV: {config.get('export_csv', True)}")
    print(f"{'='*70}")

    response = input("\nProceed with these settings? (Y/n): ").strip().lower()
    return response in ['y', 'yes', '']


# ================== STRUCTURED ARRAY DEFINITIONS FOR MEMORY OPTIMIZATION ==================
def create_source_dtype(config: Dict) -> np.dtype:
    """Create dynamic SOURCE_DTYPE with magnitude columns based on config"""
    base_fields = [
        ('ra', 'f4'),           # Right ascension (float32 saves memory)
        ('dec', 'f4'),          # Declination (float32)
        ('pos_error', 'f4'),    # Position error in arcseconds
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
        print(f"      Kept {len(df)} sources (removed {n_duplicates})")

    return df


def load_catalogs(config: Dict) -> List[pd.DataFrame]:
    """Load all catalogs specified in configuration"""
    catalogs = []
    log_conversions = []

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
        
        # Filter to keep only needed columns
        keep_cols = ['ra', 'dec', 'pos_error', 'catalog_id', 'source_id']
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
                    print(f"  Converting {col} to log10 scale (majority of values <1)")
                    df[col] = df[col].apply(lambda x: np.log10(x) if pd.notna(x) and x > 0 else x)
        
        df = df[keep_cols]
        catalogs.append(df)
        print(f"  Loaded {len(df)} sources")
    
    return catalogs, log_conversions

def process_catalog(catalog: pd.DataFrame, nside: int, config: Dict, source_dtype: np.dtype) -> Dict[int, np.ndarray]:
    """Process a single catalog into HEALPix pixels with structured arrays"""
    skycoord = SkyCoord(ra=catalog['ra'].values * u.deg,
                        dec=catalog['dec'].values * u.deg, frame='icrs')

    healpix = HEALPix(nside=nside, order='ring', frame='icrs')
    pixels = healpix.lonlat_to_healpix(skycoord.ra, skycoord.dec)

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

            # Set magnitude fields (initialize with NaN, then populate if available)
            for field_name in structured_array.dtype.names:
                if field_name.startswith('mag_'):
                    structured_array[i][field_name] = np.nan
                    original_mag_name = field_name[4:]  # Remove 'mag_' prefix
                    if original_mag_name in source_data:
                        structured_array[i][field_name] = source_data[original_mag_name]

        local_surface[pixel_id] = structured_array

    return local_surface


def create_healpix_surface(catalogs: List[pd.DataFrame], nside: int, config: Dict, source_dtype: np.dtype, max_cpus: int = 1) -> Dict[int, np.ndarray]:
    """Organize sources into HEALPix pixels using structured arrays"""

    if max_cpus == 1:
        surfaces = [process_catalog(cat, nside, config, source_dtype) for cat in tqdm(catalogs, desc="Processing catalogs (serial)")]
    else:
        worker = partial(process_catalog, nside=nside, config=config, source_dtype=source_dtype)
        with ProcessPoolExecutor(max_workers=max_cpus) as executor:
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
    # Extract search radius from config
    angular_resolutions = config.get('angular_resolutions')
    search_radius_multiplier = config.get('search_radius_multiplier', 2.0)
    search_radius_arcsec = search_radius_multiplier * max(angular_resolutions)

    # Auto-calculate parameters from search radius
    spatial_group_extent_multiplier = config.get('spatial_group_extent_multiplier', 2.5)
    max_group_extent_arcsec = spatial_group_extent_multiplier * search_radius_arcsec
    overlap_buffer_arcsec = search_radius_arcsec          # same as search radius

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

            # Use astropy for buffer zone calculations
            pixel_skycoords = SkyCoord(ra=pixel_coords[:, 0] * u.deg, dec=pixel_coords[:, 1] * u.deg, frame='icrs')
            neighbor_skycoords = SkyCoord(ra=neighbor_coords[:, 0] * u.deg, dec=neighbor_coords[:, 1] * u.deg, frame='icrs')

            # Find neighbors within radius using astropy
            unique_neighbor_indices = set()
            for i, pixel_coord in enumerate(pixel_skycoords):
                separations = pixel_coord.separation(neighbor_skycoords).arcsecond
                within_radius = np.where(separations <= search_radius_arcsec)[0]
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
            unique_sources, config,
            max_group_extent_arcsec, overlap_buffer_arcsec)
    
        pixel_groups = enhanced_groups  # Extract source groups for backwards compatibility
        all_groups.extend(pixel_groups)

    # Filter out single-source groups
    multi_source_groups = [group for group in all_groups if len(group) > 1]

    return multi_source_groups


def form_extent_limited_components_optimized(sources, config, max_extent, overlap_buffer):
    """
    Create connected components using query_pairs + union-find (45-90× speedup)
    """
    if len(sources) <= 1:
        return [sources] if sources else []

    # Calculate appropriate search radius for THIS specific group's catalogs
    search_radius_arcsec = get_catalog_appropriate_radius(sources, config)

    # Convert celestial coordinates to 3D Cartesian for cKDTree
    cartesian_coords =  build_cartesian_coords(sources)

    # Convert angular radius to chord distance
    chord_distance = angular_to_chord_distance(search_radius_arcsec)

    # Build spatial tree
    tree = cKDTree(cartesian_coords)

    # Find all pairs within search radius - SINGLE C CALL!
    all_pairs = tree.query_pairs(chord_distance, output_type='ndarray')

    # CRITICAL: Filter to keep only cross-catalog pairs
    # This prevents same-catalog chains that cause group explosion
    if len(all_pairs) > 0:
        catalog_ids = np.array([s['catalog_id'] for s in sources])
        cross_catalog_mask = catalog_ids[all_pairs[:, 0]] != catalog_ids[all_pairs[:, 1]]
        pairs = all_pairs[cross_catalog_mask]
    else:
        pairs = all_pairs

    # Get connected components
    if len(pairs) == 0:
        return [[source] for source in sources]  # All isolated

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

    # Enhance groups with separation matrices
    enhanced_groups = []
    for group_sources in final_groups:
        # Don't compute separation matrix here - it will be computed later when needed
        enhanced_groups.append({
            'sources': group_sources,
            'separation_matrix': None  # Will be computed in calculate_budavari_posteriors_optimized
        })

    return enhanced_groups

def calculate_group_extent(sources):
    """Calculate spatial extent of a group of sources"""
    if len(sources) <= 1:
        return 0.0

    ras = [s['ra'] for s in sources]
    decs = [s['dec'] for s in sources]

    # Apply cosine correction for RA span
    mean_dec = np.mean(decs)
    ra_span = (max(ras) - min(ras)) * np.cos(np.radians(mean_dec))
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
    coords = SkyCoord(ra=ras * u.deg, dec=decs * u.deg, frame='icrs')

    # Compute condensed distance matrix
    n_pairs = n * (n - 1) // 2
    distances = np.zeros(n_pairs)

    idx = 0
    for i in range(n):
        # BUG #4 FIX: Skip last iteration where coords[i+1:] would be empty
        if i >= n - 1:
            break
        # Angular separations from source i to all sources j > i
        seps = coords[i].separation(coords[i+1:]).arcsec
        # Handle scalar return for single remaining source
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

            # Use astropy for spatial query
            current_skycoords = SkyCoord(ra=current_coords[:, 0] * u.deg, dec=current_coords[:, 1] * u.deg, frame='icrs')
            neighbor_skycoords = SkyCoord(ra=neighbor_coords[:, 0] * u.deg, dec=neighbor_coords[:, 1] * u.deg, frame='icrs')

            # Find neighbors within radius using astropy
            neighbor_indices = []
            for i, current_coord in enumerate(current_skycoords):
                separations = current_coord.separation(neighbor_skycoords).arcsecond
                within_radius = np.where(separations <= search_radius)[0]
                neighbor_indices.append(within_radius)

            # Collect unique neighbor indices
            unique_neighbor_indices = set()
            for indices_array in neighbor_indices:
                unique_neighbor_indices.update(indices_array)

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


def create_all_spatial_groups(healpix_surface: Dict[int, np.ndarray], config: Dict, pixel_densities: Dict) -> List[List[Dict]]:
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
        pixel_tasks = [(pixel_id, pixel_sources_array, config, healpix_surface, pixel_densities) 
                       for pixel_id, pixel_sources_array in healpix_surface.items()]

        with ProcessPoolExecutor(max_workers=config['n_cpus']) as executor:
            results = list(tqdm(
                executor.map(process_pixel_with_spatial_indexing, pixel_tasks),
                total=len(pixel_tasks),
                desc="Processing HEALPix pixels (parallel)"
            ))

            for pixel_groups in results:
                all_groups.extend(pixel_groups)

    return all_groups


def process_pixel_with_spatial_indexing(args):
    """Process single HEALPix pixel using spatial indexing with boundary buffers"""
    pixel_id, pixel_sources_array, config, healpix_surface, pixel_densities = args

    # Convert structured array to dict list for spatial grouping
    pixel_sources = structured_array_to_dict_list(pixel_sources_array)

    # Add boundary buffer sources
    extended_sources = get_pixel_with_boundary_buffer(pixel_id, pixel_sources_array, healpix_surface, config)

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

def build_catalog_histogram_parallel(task):
    """Helper function for parallel histogram building"""
    catalog_id, catalog_data, mag_columns = task

    # Build histogram for this catalog
    histogram = build_single_catalog_histogram(catalog_data, mag_columns)

    return catalog_id, histogram


# ================== BAYESIAN MATCHING ================== 
def get_catalog_appropriate_radius(sources, config):
    """Calculate search radius appropriate for the catalogs present in this group"""
    catalog_ids = set(s['catalog_id'] for s in sources)
    angular_resolutions = config.get('angular_resolutions')

    # Find the maximum resolution among catalogs actually present
    relevant_resolutions = []
    for cat_id in catalog_ids:
        if cat_id < len(angular_resolutions):
            relevant_resolutions.append(angular_resolutions[cat_id])

    if relevant_resolutions:
        max_relevant = max(relevant_resolutions)
    else:
        max_relevant = 1.0  # fallback

    return config['search_radius_multiplier'] * max_relevant


def estimate_coverage_adaptive_subdivision(cat_sources, nside):
    """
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

            # Estimate covered area using adaptive subdivision
            coverage_sr = estimate_coverage_adaptive_subdivision(cat_sources, nside)
            pixel_coverage[pixel_id][cat_id] = coverage_sr

            # Compute local density: sources / covered_area
            if coverage_sr > 0:
                density = n_sources / coverage_sr
            else:
                # Fallback: use full pixel area
                density = n_sources / pixel_area_sr

            pixel_densities[pixel_id][cat_id] = density

    print(f"✓ Computed densities and coverage for {len(pixel_densities)} pixels")
    print("=" * 80)
    print()

    return pixel_densities, pixel_coverage

def calculate_source_density_prior(sources: List[Dict], pixel_id: int, config: Dict, 
                                      pixel_densities: Dict, pixel_coverage: Dict) -> float:
    """
    Calculate Bayesian prior using Pineau et al. (2017) spurious association approach.
    
    Formula: prior = 1 / (1 + λ_spur)
    
    where:
        - λ_spur = geometric_factor × ∏ρᵢ
        - geometric_factor = [π × Σσᵢ² × k²]^(n-1) / (n-1)!
        - Σσᵢ² = sum of positional variances (NOT inverse-variance weighted)
    
    Physical interpretation: This is the Poisson probability of zero spurious
    associations in the acceptance region. Uses sum of variances (Pineau approach)
    which is dominated by the worst-precision catalog.
    
    References:
        - Pineau et al. (2017, A&A, 597, A89, Eq. 74)
        - Budavári & Szalay (2008, ApJ, 679, 301)
    """
    from math import factorial

    if pixel_id not in pixel_densities or pixel_id not in pixel_coverage:
        return 1.0

    n = len(sources)
    if n < 2:
        return 1.0

    # Collect densities and positional errors
    densities = []
    sigma_rad_list = []
    angular_resolutions = config['angular_resolutions']

    for src in sources:
        cat_id = src['catalog_id']

        # Get local density (sources per steradian)
        rho = pixel_densities[pixel_id].get(cat_id, 1.0)
        rho = max(rho, 1e-10)
        densities.append(rho)

        # Get positional error and convert to radians
        sigma_arcsec = src.get('pos_error', angular_resolutions[cat_id] / 3.0)
        sigma_arcsec = max(sigma_arcsec, 0.01)
        sigma_rad = np.radians(sigma_arcsec / 3600.0)
        sigma_rad_list.append(sigma_rad)

    # Sum of variances (Pineau approach - NOT inverse-variance weighted)
    sum_sigma_sq = sum(s**2 for s in sigma_rad_list)

    # Search radius multiplier
    k_sigma = config.get('search_radius_multiplier', 3.0)
    k_gamma_sq = k_sigma ** 2

    # Geometric factor from Pineau Eq. 74
    geometric_factor = (np.pi * sum_sigma_sq * k_gamma_sq) ** (n - 1)
    geometric_factor /= factorial(n - 1)

    # Expected spurious associations
    rho_product = np.prod(densities)
    lambda_spur = geometric_factor * rho_product

    # Prior = P(true match) = P(zero spurious) = 1 / (1 + λ_spur)
    prior = 1.0 / (1.0 + lambda_spur)

    # Numerical bounds
    prior = max(prior, 1e-20)
    prior = min(prior, 1.0)

    return prior


def calculate_log_prior(sources: List[Dict], pixel_id: int, config: Dict, 
                          pixel_densities: Dict, pixel_coverage: Dict) -> float:
    """
    Calculate log of Bayesian prior using Pineau et al. (2017) approach.
    
    Returns log(prior) for numerical stability in log-space calculations.
    
    Formula: log(prior) = -log(1 + λ_spur)
    """
    from math import factorial, lgamma

    if pixel_id not in pixel_densities or pixel_id not in pixel_coverage:
        return 0.0  # log(1.0)

    n = len(sources)
    if n < 2:
        return 0.0

    # Collect densities and positional errors
    log_densities = []
    sigma_rad_list = []
    angular_resolutions = config['angular_resolutions']

    for src in sources:
        cat_id = src['catalog_id']

        rho = pixel_densities[pixel_id].get(cat_id, 1.0)
        rho = max(rho, 1e-10)
        log_densities.append(np.log(rho))

        sigma_arcsec = src.get('pos_error', angular_resolutions[cat_id] / 3.0)
        sigma_arcsec = max(sigma_arcsec, 0.01)
        sigma_rad = np.radians(sigma_arcsec / 3600.0)
        sigma_rad_list.append(sigma_rad)

    # Sum of variances
    sum_sigma_sq = sum(s**2 for s in sigma_rad_list)

    k_sigma = config.get('search_radius_multiplier', 3.0)
    k_gamma_sq = k_sigma ** 2

    # Log of geometric factor
    # log[(π × Σσ² × k²)^(n-1) / (n-1)!]
    log_geometric = (n - 1) * np.log(np.pi * sum_sigma_sq * k_gamma_sq)
    log_geometric -= lgamma(n)  # lgamma(n) = log((n-1)!)

    # Log of density product
    log_rho_product = sum(log_densities)

    # Log of λ_spur
    log_lambda_spur = log_geometric + log_rho_product

    # Log of prior = log(1 / (1 + λ_spur)) = -log(1 + λ_spur)
    # Use log1p for numerical stability when λ_spur is small
    lambda_spur = np.exp(log_lambda_spur)
    log_prior = -np.log1p(lambda_spur)

    # Bounds
    log_prior = max(log_prior, -46.0)  # corresponds to ~1e-20
    log_prior = min(log_prior, 0.0)    # corresponds to 1.0

    return log_prior


def calculate_pineau_position_likelihood(sources: List[Dict], config: Dict) -> float:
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
        B_pos: Position Bayes factor (float)
    """
    n = len(sources)
    if n < 2:
        return 0.0

    # Extract positions and uncertainties
    ras = np.array([s['ra'] for s in sources])
    decs = np.array([s['dec'] for s in sources])
    sigmas_arcsec = np.array([s['pos_error'] for s in sources])  # in arcsec

    # Guard against zero/very small position errors
    sigmas_arcsec = np.clip(sigmas_arcsec, 1e-10, 1e10)

    # Inverse variance weights
    weights = 1.0 / (sigmas_arcsec ** 2)
    sum_weights = np.sum(weights)

    if sum_weights <= 0:
        return 0.0

    # Step 1: Estimate true source position (weighted mean)
    # This is the maximum likelihood estimate for Gaussian errors
    ra_true = np.sum(weights * ras) / sum_weights
    dec_true = np.sum(weights * decs) / sum_weights

    # Step 2: Calculate offsets from estimated true position
    # IMPORTANT: Account for cos(dec) factor for RA
    delta_ra = (ras - ra_true) * np.cos(np.radians(decs))  # degrees → sky distance
    delta_dec = decs - dec_true  # degrees

    # Convert to arcseconds for chi-squared calculation
    delta_ra_arcsec = delta_ra * 3600.0
    delta_dec_arcsec = delta_dec * 3600.0

    # Step 3: Calculate chi-squared (sum of normalized squared distances)
    delta_sq = delta_ra_arcsec**2 + delta_dec_arcsec**2
    # FIXED 2025-11-29: Removed double-weighting (weights already = 1/σ²)
    chi_squared = np.sum(delta_sq / sigmas_arcsec**2)

    # Step 4: Calculate likelihood components
    # For 2D positions (RA, Dec), covariance matrices are 2×2
    # FIXED 2025-11-29: Corrected for 2D positions (was using 1D formulas)
    # Determinant of combined 2×2 covariance: det(Σ) = (∑w_i)^(-2)
    det_Sigma = 1.0 / (sum_weights ** 2)

    # Product of individual 2×2 determinants: ∏det(V_i) = ∏σ_i^4 (for isotropic errors)
    det_product = np.prod(sigmas_arcsec ** 4)

    # Step 5: Position Bayes factor (Pineau chi-squared + Budavári normalization)
    # B_pos = √[det(Σ) / ∏det(V_i)] × exp(-χ²/2) × 2^(n-1)

    # Log-space for numerical stability (with epsilon guards)
    log_det_ratio = 0.5 * (np.log(max(det_Sigma, 1e-300)) - np.log(max(det_product, 1e-300)))
    log_exponential = -0.5 * chi_squared
    # FIXED 2025-01-07: Changed from -(n-1)*log(2π) to +(n-1)*log(2)
    # The (2π)^(n-1) was a probability density normalization, but we need a Bayes factor.
    # Using 2^(n-1) (Budavári & Szalay 2008) correctly rewards n-way matches when
    # sources are well-aligned. See NWAY implementation for reference.
    log_normalization = (n - 1) * np.log(2)

    log_B_pos = log_det_ratio + log_exponential + log_normalization

    # Convert back to linear space with clipping
    B_pos = np.exp(np.clip(log_B_pos, -700, 700))

    # Ensure finite and positive
    if not np.isfinite(B_pos) or B_pos <= 0:
        B_pos = 0.0

    return B_pos


def calculate_photometric_bayes_factor(sources: List[Dict], config: Dict, photometric_distributions: Dict = None) -> float:
    """Calculate photometric Bayes factor using pre-computed distributions"""

    if photometric_distributions is None:
        return 1.0  # No photometric information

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


def calculate_max_separation_streaming(sources: List[Dict]) -> float:
    """Calculate max separation without storing full matrix - O(N²) time, O(1) memory"""
    if len(sources) < 2:
        return 0.0

    max_sep = 0.0
    n = len(sources)
    for i in range(n):
        for j in range(i + 1, n):
            sep = angular_separation(sources[i]['ra'], sources[i]['dec'],
                                    sources[j]['ra'], sources[j]['dec'])
            max_sep = max(max_sep, sep)
    return max_sep


def process_group_without_photometry(sources, config, pixel_id, pixel_densities, pixel_coverage, group_id):
    """Process group when photometric distributions are None - position-only matching"""
    print(f"  Processing group {group_id} WITHOUT photometry (B_phot = 1.0)")

    # Generate hypotheses using position only
    hypotheses = generate_all_match_hypotheses(sources, config)

    if not hypotheses:
        return ([], 0.0)

    group_results = []
    for hyp in hypotheses:
        # Calculate position-based Bayes factor only
        B_pos = calculate_budavari_bayes_factor_streaming(
            hyp['sources'], config,
            separation_matrix=None, all_sources=sources
        )

        # Calculate prior
        prior = calculate_source_density_prior(
            hyp['sources'], pixel_id, config, pixel_densities, pixel_coverage
        )

        # B_phot = 1.0 (no photometric information)
        posterior = B_pos * prior

        group_results.append({
            'sources': hyp['sources'],
            'B_pos': B_pos,
            'B_phot': 1.0,  # No photometry
            'prior': prior,
            'posterior': posterior,
            'group_id': group_id,
            'group_size': len(sources)
        })

    # Calculate null hypothesis
    null_posterior = 0.0
    for src in sources:
        single_prior = calculate_source_density_prior(
            [src], pixel_id, config, pixel_densities, pixel_coverage
        )
        null_posterior += single_prior

    return (group_results, null_posterior)


def process_single_spatial_group(args):
    """Process single spatial group - for parallel execution"""
    try:
        group_id, group, config, photometric_distributions, pixel_densities, pixel_coverage = args

        # Handle enhanced groups with pre-computed separation matrix
        if isinstance(group, dict) and 'sources' in group:
            sources = group['sources']
        else:
            sources = group

        if len(sources) < 2:
            return None

        pixel_id = sources[0].get('pixel', None) if sources else None

        # DEBUG: Check if photometric_distributions is None
        if photometric_distributions is None:
            print(f"WARNING: Group {group_id} received None for photometric_distributions")
            # Return results with B_phot = 1.0 (no photometric information)
            return process_group_without_photometry(sources, config, pixel_id, pixel_densities, pixel_coverage, group_id)

        group_results, null_posterior = calculate_budavari_posteriors_streaming(
            sources, config, pixel_id,
            photometric_distributions, pixel_densities, pixel_coverage
        )

        # Add group metadata
        for result in group_results:
            result['group_id'] = group_id
            result['group_size'] = len(sources)

        return (group_results, null_posterior)

    except Exception as e:
      import traceback
      print(f"\nERROR in group {group_id} ({len(sources) if 'sources' in locals() else '?'} sources):\n{traceback.format_exc()}")
      return None


def generate_all_match_hypotheses(sources: List[Dict], config: Dict,
                                pixel_id: int = None,
                                photometric_distributions: Dict = None,
                                pixel_densities: Dict = None) -> List[Dict]:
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
    exhaustive_threshold = config.get('hypothesis_exhaustive_threshold', 15)

    # STRATEGY 1: Exhaustive (small groups - always symmetric)
    if n_sources <= exhaustive_threshold:
        return generate_hypotheses_exhaustive(catalog_sources, catalog_ids)

    # STRATEGY 2: Symmetric K-NN (large groups)
    else:
        return generate_hypotheses_symmetric_knn(
            sources, catalog_sources, catalog_ids, config
        )


def generate_hypotheses_exhaustive(catalog_sources: Dict, catalog_ids: List[int]) -> List[Dict]:
    """
    Exhaustive hypothesis generation - fully symmetric by definition.
    Generates ALL possible n-way cross-catalog matches.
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
                }
                all_hypotheses.append(hypothesis)

    return all_hypotheses


# ═══════════════════════════════════════════════════════════════════════════
# SMART CATALOG SELECTION HELPER FUNCTIONS (Section 25)
# ═══════════════════════════════════════════════════════════════════════════

def get_adaptive_k(sigma_anchor: float, config: Dict) -> int:
    """
    Get k value based on anchor's position error.

    Precise sources (sigma <= threshold) use smaller k.
    Imprecise sources (sigma > threshold) use larger k.
    """
    k_min = config.get('knn_k_hypothesis_min', 4)
    k_max = config.get('knn_k_hypothesis_max', 6)
    threshold = config.get('adaptive_k_sigma_threshold', 2.0)

    if not np.isfinite(sigma_anchor) or sigma_anchor <= 0:
        return k_min

    return k_max if sigma_anchor > threshold else k_min


def get_search_radius_for_anchor(anchor_source: Dict, config: Dict) -> float:
    """
    Calculate search radius for a single anchor.

    Formula: radius = multiplier * sqrt(sigma_anchor^2 + sigma_max^2)
    """
    sigma_anchor = anchor_source.get('pos_error', 1.0)
    if not np.isfinite(sigma_anchor) or sigma_anchor <= 0:
        sigma_anchor = 1.0

    angular_resolutions = config.get('angular_resolutions', [1.0])
    sigma_max = max(angular_resolutions) if angular_resolutions else 1.0

    multiplier = config.get('search_radius_multiplier', 3.0)
    return multiplier * np.sqrt(sigma_anchor**2 + sigma_max**2)


def estimate_B_pos_for_ranking(anchor_source: Dict, candidate_source: Dict,
                                separation_arcsec: float) -> float:
    """
    Fast B_pos approximation for ranking catalogs.
    Only needs relative ordering, not absolute values.

    BUG #1 FIX: Division by zero protection included.
    """
    sigma_a = anchor_source.get('pos_error', 1.0)
    sigma_c = candidate_source.get('pos_error', 1.0)

    if not np.isfinite(sigma_a) or sigma_a <= 0:
        sigma_a = 1.0
    if not np.isfinite(sigma_c) or sigma_c <= 0:
        sigma_c = 1.0

    sigma_sq = sigma_a**2 + sigma_c**2

    # BUG #1 FIX: Division by zero protection
    if sigma_sq <= 0:
        return 0.0

    chi_sq = separation_arcsec**2 / sigma_sq

    # Avoid exp underflow: exp(-350) ~ 1e-152
    if chi_sq > 700:
        return 0.0
    return np.exp(-chi_sq / 2)


def estimate_B_pos_for_hypothesis(sources: List[Dict]) -> float:
    """
    Estimate B_pos for a multi-source hypothesis using weighted mean position.

    Uses Pineau-style chi-squared calculation:
    1. Calculate weighted mean position
    2. Calculate chi-squared from weighted mean
    3. Return exp(-chi^2/2) * 2^(n-1)

    BUG #7 FIX: Division by zero protection on sum_weights.
    SCIENTIFIC: Includes 2^(n-1) Budavari normalization factor.
    """
    if len(sources) < 2:
        return 1.0  # Single source has no positional constraint

    # Calculate weights (inverse variance)
    weights = []
    for s in sources:
        sigma = s.get('pos_error', 1.0)
        if not np.isfinite(sigma) or sigma <= 0:
            sigma = 1.0
        weights.append(1.0 / (sigma ** 2))

    # BUG #7 FIX: Protect against division by zero
    sum_weights = max(sum(weights), 1e-10)
    if sum_weights <= 1e-10:
        return 0.0

    # Calculate weighted mean position
    ra_mean = sum(w * s['ra'] for w, s in zip(weights, sources)) / sum_weights
    dec_mean = sum(w * s['dec'] for w, s in zip(weights, sources)) / sum_weights

    # Calculate chi-squared: sum of weighted squared distances from mean
    chi_sq = 0.0
    for w, s in zip(weights, sources):
        # Angular separation from weighted mean (small angle approx for speed)
        d_ra = (s['ra'] - ra_mean) * np.cos(np.radians(dec_mean)) * 3600  # arcsec
        d_dec = (s['dec'] - dec_mean) * 3600  # arcsec
        sep_sq = d_ra**2 + d_dec**2
        sigma = s.get('pos_error', 1.0)
        if sigma <= 0:
            sigma = 1.0
        chi_sq += sep_sq / (sigma ** 2)

    # Avoid underflow
    if chi_sq > 700:
        return 0.0

    # SCIENTIFIC: 2^(n-1) Budavari normalization - rewards n-way matches
    n_sources = len(sources)
    return np.exp(-chi_sq / 2) * (2 ** (n_sources - 1))


# ═══════════════════════════════════════════════════════════════════════════
# ORIGINAL K-NN FUNCTION (renamed for wrapper pattern)
# ═══════════════════════════════════════════════════════════════════════════

def _generate_hypotheses_all_catalogs(sources: List[Dict],
                                      catalog_sources: Dict,
                                      catalog_ids: List[int],
                                      config: Dict) -> List[Dict]:
    """
    Original K-NN hypothesis generation (renamed from generate_hypotheses_symmetric_knn).

    ALGORITHM:
    1. Sample random hypotheses to estimate quality distribution
    2. Calculate dynamic threshold (top X percentile)
    3. Generate hypotheses from ALL anchor directions (full symmetry)
    4. Deduplicate using source-set hashing
    5. Filter by quality threshold

    This ensures complete symmetry - every catalog gets a turn as anchor.
    """
    n_sources = len(sources)
    max_hypotheses = config.get('max_hypotheses_per_group', 100000)
    absolute_min = config.get('min_bayes_factor_threshold', 1e-6)
    k_neighbors = config.get('knn_k', 10)

    if 'random_seed' in config:
        random.seed(config['random_seed'])
        np.random.seed(config['random_seed'])

    # ═══════════════════════════════════════════════════════════════
    # PASS 1: SAMPLE TO ESTIMATE DISTRIBUTION
    # ═══════════════════════════════════════════════════════════════
    n_sample = min(1000, max_hypotheses // 10)
    # separation_matrix = precompute_separation_matrix(sources)
    if n_sources <= config.get('separation_matrix_threshold', 300):
        separation_matrix = precompute_separation_matrix(sources)
        use_matrix = True
    else:
        separation_matrix = None
        use_matrix = False

    sample_B_pos = []
    for _ in range(n_sample):
        n_cats = random.randint(2, len(catalog_ids))
        selected_cats = random.sample(catalog_ids, n_cats)

        try:
            selected_sources = [random.choice(catalog_sources[cat]) for cat in selected_cats]
            if use_matrix:
                B_pos_est = estimate_B_pos_fast(selected_sources, separation_matrix, sources)
            else:
                B_pos_est = estimate_B_pos_fast(selected_sources)
            sample_B_pos.append(B_pos_est)
        except (IndexError, ValueError):
            continue

    if len(sample_B_pos) < 10:
        return generate_hypotheses_exhaustive(catalog_sources, catalog_ids)[:max_hypotheses]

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
    # ═══════════════════════════════════════════════════════════════
    # Build separate spatial tree for EACH catalog
    catalog_trees = {}
    catalog_source_lists = {}

    for cat_id in catalog_ids:
        cat_sources = catalog_sources[cat_id]
        if cat_sources:
            cat_coords = build_cartesian_coords(cat_sources)
            catalog_trees[cat_id] = cKDTree(cat_coords)
            catalog_source_lists[cat_id] = cat_sources

    # Use dictionary to track unique hypotheses (deduplication)
    # Key: frozenset of (catalog_id, source_id) tuples
    unique_hypotheses = {}

    # For each possible n-way match level (2-way, 3-way, 4-way, ...)
    for n_cats in range(2, len(catalog_ids) + 1):

        # For each catalog combination
        for catalog_subset in combinations(catalog_ids, n_cats):

            # ═══════════════════════════════════════════════════════
            # SYMMETRIC: Try EVERY catalog as anchor
            # ═══════════════════════════════════════════════════════
            for anchor_cat in catalog_subset:
                other_cats = [cat for cat in catalog_subset if cat != anchor_cat]

                # For each source in anchor catalog
                for anchor_source in catalog_sources[anchor_cat]:
                    anchor_coord = build_cartesian_coords([anchor_source])[0]

                    # Query K nearest in EACH other catalog
                    catalog_matches = {}
                    for other_cat in other_cats:
                        if other_cat not in catalog_trees:
                            catalog_matches[other_cat] = []
                            continue

                        n_in_catalog = len(catalog_source_lists[other_cat])
                        k_query = min(k_neighbors, n_in_catalog)

                        if k_query == 0:
                            catalog_matches[other_cat] = []
                            continue

                        distances, indices = catalog_trees[other_cat].query(
                            anchor_coord, k=k_query
                        )

                        # ADD: Filter by maximum search radius
                        max_search_radius = get_catalog_appropriate_radius(sources, config)
                        max_chord_dist = 2 * np.sin(np.radians(max_search_radius / 3600) / 2)

                        # Convert arrays to consistent 1D
                        distances = np.atleast_1d(distances)
                        indices = np.atleast_1d(indices)

                        # Keep only neighbors within search radius
                        valid_mask = distances <= max_chord_dist
                        valid_indices = indices[valid_mask]

                        catalog_matches[other_cat] = [
                            catalog_source_lists[other_cat][idx] for idx in valid_indices
                        ]


                    # Skip if missing matches from any required catalog
                    if not all(len(catalog_matches.get(cat, [])) > 0 for cat in other_cats):
                        continue

                    # Generate combinations among K-nearest
                    match_lists = [catalog_matches[cat] for cat in other_cats]

                    for combo in product(*match_lists):
                        hypothesis_sources = [anchor_source] + list(combo)

                        # Create unique key for deduplication
                        # Use frozenset of (catalog_id, source_id) tuples
                        source_keys = frozenset([
                            (s['catalog_id'], s['source_id']) for s in hypothesis_sources
                        ])

                        # Skip if already generated from different anchor direction
                        if source_keys in unique_hypotheses:
                            continue

                        # Quality check
                        if use_matrix:
                            B_pos_est = estimate_B_pos_fast(hypothesis_sources, separation_matrix, sources)
                        else:
                            B_pos_est = estimate_B_pos_fast(hypothesis_sources)

                        if B_pos_est >= dynamic_threshold:
                            # Store with quality estimate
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

    # If we exceeded the limit, keep only the BEST ones (sorted by quality)
    if len(all_hypotheses_with_quality) > max_hypotheses:
        print(f"  Group generated {len(all_hypotheses_with_quality)} hypotheses, selecting top {max_hypotheses} by quality")

        # Sort by B_pos estimate (descending - best first)
        all_hypotheses_with_quality.sort(
            key=lambda h: h['B_pos_estimate'],
            reverse=True
        )

        # Keep only top-K
        all_hypotheses_with_quality = all_hypotheses_with_quality[:max_hypotheses]

    # Convert to final format (remove B_pos_estimate field)
    final_hypotheses = []
    for hyp_dict in all_hypotheses_with_quality:
        final_hypotheses.append({
            'sources': hyp_dict['sources'],
            'catalog_ids': hyp_dict['catalog_ids'],
            'n_catalogs': hyp_dict['n_catalogs'],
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
    Smart catalog selection with HIERARCHICAL matching for 100+ catalogs.

    All catalogs are treated equally - each can be an anchor.
    For each anchor:
      1. Query ALL catalogs, rank by B_pos
      2. Build hypothesis hierarchically: start with 2-way, add catalogs if they improve B_pos

    Complexity: O(N * k) per anchor instead of O(k^N) - LINEAR not EXPONENTIAL
    """
    max_n_way = config.get('max_n_way_match', 10)
    max_hypotheses = config.get('max_hypotheses_per_group', 100000)
    min_B_pos_improvement = config.get('min_B_pos_improvement', 1.1)

    n_sources = len(sources)
    n_catalogs = len(catalog_ids)

    # Edge cases
    if n_sources == 0:
        return []
    if n_catalogs < 2:
        return []

    # Small groups: use exhaustive (already symmetric)
    if n_sources <= config.get('hypothesis_exhaustive_threshold', 20):
        return generate_hypotheses_exhaustive(catalog_sources, catalog_ids)

    # ═══════════════════════════════════════════════════════════════
    # BUILD KD-TREES (once per catalog)
    # ═══════════════════════════════════════════════════════════════
    catalog_trees = {}
    catalog_source_lists = {}

    for cat_id in catalog_ids:
        cat_sources = catalog_sources.get(cat_id, [])
        if cat_sources:
            try:
                coords = build_cartesian_coords(cat_sources)
                catalog_trees[cat_id] = cKDTree(coords)
                catalog_source_lists[cat_id] = cat_sources
            except Exception:
                continue

    valid_catalog_ids = list(catalog_trees.keys())
    if len(valid_catalog_ids) < 2:
        return []

    # ═══════════════════════════════════════════════════════════════
    # MAIN LOOP: SYMMETRIC ANCHORING WITH HIERARCHICAL MATCHING
    # ═══════════════════════════════════════════════════════════════
    unique_hypotheses = {}

    for anchor_cat in valid_catalog_ids:
        anchor_sources = catalog_source_lists[anchor_cat]

        for anchor_source in anchor_sources:
            anchor_coord = build_cartesian_coords([anchor_source])[0]
            anchor_sigma = anchor_source.get('pos_error', 1.0)

            # Adaptive k based on anchor's position error
            k_hypothesis = get_adaptive_k(anchor_sigma, config)

            # Search radius for this anchor
            search_radius = get_search_radius_for_anchor(anchor_source, config)

            # BUG #6 FIX: Check for invalid search radius
            if not np.isfinite(search_radius) or search_radius <= 0:
                continue

            max_chord = 2 * np.sin(np.radians(search_radius / 3600) / 2)

            # ─────────────────────────────────────────────────────────
            # STEP 1: Query ALL other catalogs, get best match from each
            # ─────────────────────────────────────────────────────────
            catalog_best_matches = []

            for other_cat in valid_catalog_ids:
                if other_cat == anchor_cat:
                    continue

                tree = catalog_trees[other_cat]
                sources_list = catalog_source_lists[other_cat]

                # BUG #1 FIX: Guard against empty sources_list or missing tree
                if not sources_list or tree is None:
                    continue

                k_query = min(k_hypothesis, len(sources_list))
                if k_query == 0:
                    continue

                distances, indices = tree.query(anchor_coord, k=k_query)
                distances = np.atleast_1d(distances)
                indices = np.atleast_1d(indices)

                # Filter by search radius
                valid_mask = distances <= max_chord
                if not np.any(valid_mask):
                    continue

                valid_dists = distances[valid_mask]
                valid_idxs = indices[valid_mask]

                # BUG #2 FIX: Bounds checking on indices
                matched = []
                for i in valid_idxs:
                    idx = int(i)
                    if 0 <= idx < len(sources_list):
                        matched.append(sources_list[idx])

                # BUG #3 FIX: Check for empty matched list
                if not matched:
                    continue

                # Convert chord to arcsec for B_pos
                best_sep = 2 * np.degrees(np.arcsin(np.clip(valid_dists[0]/2, -1, 1))) * 3600
                best_B_pos = estimate_B_pos_for_ranking(anchor_source, matched[0], best_sep)

                if best_B_pos > 0:
                    catalog_best_matches.append((other_cat, best_B_pos, matched[0]))

            if not catalog_best_matches:
                continue

            # ─────────────────────────────────────────────────────────
            # STEP 2: Rank catalogs by B_pos (best first)
            # ─────────────────────────────────────────────────────────
            catalog_best_matches.sort(key=lambda x: x[1], reverse=True)

            # ─────────────────────────────────────────────────────────
            # STEP 3: HIERARCHICAL MATCHING
            # Start with anchor, add catalogs one by one if they improve B_pos
            # ─────────────────────────────────────────────────────────
            current_hypothesis = [anchor_source]
            current_B_pos = 1.0

            for cat_id, match_B_pos, best_source in catalog_best_matches:
                if len(current_hypothesis) >= max_n_way:
                    break

                trial_hypothesis = current_hypothesis + [best_source]
                trial_B_pos = estimate_B_pos_for_hypothesis(trial_hypothesis)

                # Only add if it improves B_pos (or if first addition)
                if len(current_hypothesis) == 1 or trial_B_pos >= current_B_pos * min_B_pos_improvement:
                    current_hypothesis = trial_hypothesis
                    current_B_pos = trial_B_pos

            # ─────────────────────────────────────────────────────────
            # STEP 4: Save hypothesis if it has at least 2 sources
            # ─────────────────────────────────────────────────────────
            if len(current_hypothesis) >= 2:
                source_key = frozenset(
                    (s['catalog_id'], s['source_id']) for s in current_hypothesis
                )

                if source_key not in unique_hypotheses:
                    unique_hypotheses[source_key] = {
                        'sources': current_hypothesis,
                        'catalog_ids': sorted(s['catalog_id'] for s in current_hypothesis),
                        'n_catalogs': len(current_hypothesis)
                    }

    # ═══════════════════════════════════════════════════════════════
    # RETURN (limit if needed)
    # ═══════════════════════════════════════════════════════════════
    all_hypotheses = list(unique_hypotheses.values())

    if len(all_hypotheses) > max_hypotheses:
        all_hypotheses.sort(key=lambda h: h['n_catalogs'], reverse=True)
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
        return generate_hypotheses_exhaustive(catalog_sources, catalog_ids)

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


def calculate_budavari_posteriors_streaming(spatial_group: List[Dict], config: Dict,
                                        pixel_id: int,
                                        photometric_distributions: Dict, 
                                        pixel_densities: Dict,
                                        pixel_coverage: Dict) -> Tuple[List[Dict], float]:
    """Memory-efficient streaming calculation - NO matrix storage"""

    # Generate all match hypotheses for this spatial group
    all_hypotheses = generate_all_match_hypotheses(
      spatial_group, config, pixel_id,
      photometric_distributions, pixel_densities
    )

    if not all_hypotheses:
        return [], 1.0

    # Process each hypothesis with streaming distance calculation
    hypothesis_results = []

    for hypothesis in all_hypotheses:
        sources = hypothesis['sources']

        # Calculate Bayes factor with streaming distances (no matrix!)
        bf_components = calculate_budavari_bayes_factor_streaming(
            sources, config, pixel_id, photometric_distributions, pixel_densities, pixel_coverage
        )

        # Calculate max separation with streaming approach
        max_sep = calculate_max_separation_streaming(sources)

        result = {**hypothesis, **bf_components, 'max_separation': max_sep}
        hypothesis_results.append(result)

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

    # Null hypothesis posterior
    null_posterior = np.exp(-log_evidence)

    return hypothesis_results, null_posterior

def calculate_budavari_bayes_factor_streaming(sources: List[Dict], config: Dict,
                                pixel_id: int,
                                photometric_distributions: Dict,
                                pixel_densities: Dict,
                                pixel_coverage: Dict) -> Dict:
    """
    Calculate Bayes factor with streaming distance calculation - no matrix storage.

    Supports two methods:
    - 'budavari2008': Original Budavári & Szalay (2008) pairwise approach
    - 'pineau2017': Pineau et al. (2017) joint likelihood approach (DEFAULT)

    Method selected via config['matching_method']
    """

    if len(sources) < 2:
        return {'B_pos': 0.0, 'B_phot': 1.0, 'prior': 1.0, 'B_total': 0.0}

    # BUG #3 FIX: Validate config in multiprocessing context
    # Ensure required keys have safe defaults if missing (can happen in child processes)
    if config is None:
        return {'B_pos': 0.0, 'B_phot': -99, 'prior': -99, 'B_total': 0.0, 'match_probability': -99}

    min_threshold = config.get('min_bayes_factor_threshold', 1e-6)

    # Get matching method from config (default to Pineau 2017)
    matching_method = config.get('matching_method', 'pineau2017')

    # ===================================================================
    # 1. POSITION LIKELIHOOD CALCULATION (method-dependent)
    # ===================================================================

    if matching_method == 'pineau2017':
        # --- PINEAU ET AL. (2017) METHOD ---
        # Estimate true position, measure chi-squared from weighted mean
        # Better for n-way matches with mixed precisions
        B_pos = calculate_pineau_position_likelihood(sources, config)

    elif matching_method == 'budavari2008':
        # --- BUDAVÁRI & SZALAY (2008) METHOD ---
        # Pairwise comparison approach (original implementation)
        # Guard against zero/very small position errors
        weights = np.array([1.0 / max(s['pos_error']**2, 1e-10) for s in sources])
        if np.any(weights <= 0) or len(sources) < 2:
            B_pos = 0.0
        else:
            n = len(sources)
            sum_weights = np.sum(weights)
            prod_weights = np.prod(weights)

            pairwise_sum = 0.0
            for i in range(n):
                for j in range(i + 1, n):
                    sep = angular_separation(sources[i]['ra'], sources[i]['dec'],
                                            sources[j]['ra'], sources[j]['dec'])
                    psi_sq = sep**2
                    pairwise_sum += weights[i] * weights[j] * psi_sq

            try:
                # Log-space calculation for numerical stability
                log_normalization = (n - 1) * np.log(2)
                if sum_weights <= 0 or prod_weights <= 0:
                    return {
                        'B_pos': 0.0,
                        'B_phot': -99,
                        'prior': -99,
                        'B_total': 0.0,
                        'match_probability': -99
                    }
                log_weight_factor = np.log(prod_weights) - np.log(sum_weights)
                log_exponential = -pairwise_sum / (2 * sum_weights)
                log_B_pos = log_normalization + log_weight_factor + log_exponential
                B_pos = np.exp(np.clip(log_B_pos, -np.inf, 700))
                if not np.isfinite(B_pos) or B_pos <= 0:
                    B_pos = 0.0
            except (OverflowError, ZeroDivisionError, FloatingPointError):
                B_pos = 0.0
    else:
        raise ValueError(f"Unknown matching_method: {matching_method}. Use 'budavari2008' or 'pineau2017'.")


    if B_pos < min_threshold:  # Early exit for bad positional matches
        return {'B_pos': B_pos, 'B_phot': -99, 'prior': -99, 'B_total': B_pos, 'match_probability': -99}

    # 2. Prior calculation
    if pixel_densities and pixel_id is not None:
        prior = calculate_source_density_prior(sources, pixel_id, config, pixel_densities, pixel_coverage)
    else:
        match_probability = B_pos / (B_pos + 1.0)
        return {'B_pos': B_pos, 'B_phot': -99, 'prior': -99, 'B_total': B_pos, 'match_probability': match_probability}

    # Convert to log-space for numerical stability
    log_B_pos = np.log(max(B_pos, 1e-300))
    log_prior = np.log(max(prior, 1e-300))

    # Early exit using posterior probability threshold (adapts to field density)
    posterior_threshold = config.get('posterior_probability_threshold', 0.05)

    # Calculate posterior from position + prior only in log-space
    log_B_pos_prior = log_B_pos + log_prior
    B_pos_times_prior = np.exp(np.clip(log_B_pos_prior, -700, 700))
    posterior_pos_only = B_pos_times_prior / (B_pos_times_prior + 1.0)

    # Early exit if position evidence is extremely weak
    # Use 10% of threshold (even strong photometry won't help)
    if posterior_pos_only < posterior_threshold * 0.1:
        match_probability = B_pos_times_prior / (B_pos_times_prior + 1.0)
        return {'B_pos': B_pos, 'B_phot': -99, 'prior': prior, 'B_total': B_pos_times_prior, 'match_probability': match_probability}

    # 3. Photometric calculation
    if photometric_distributions:
        B_phot = calculate_photometric_bayes_factor(sources, config, photometric_distributions)
    else:
        match_probability = B_pos_times_prior / (B_pos_times_prior + 1.0)
        return {'B_pos': B_pos, 'B_phot': -99, 'prior': prior, 'B_total': B_pos_times_prior, 'match_probability': match_probability}

    # Total in log-space
    log_B_phot = np.log(max(B_phot, 1e-300))
    log_B_total = log_B_pos + log_B_phot + log_prior

    # Convert back for compatibility
    B_total = np.exp(np.clip(log_B_total, -700, 700))

    match_probability = B_total / (B_total + 1.0)

    return {'B_pos': B_pos, 'B_phot': B_phot, 'prior': prior, 'B_total': B_total, 'match_probability': match_probability}


def solve_global_budavari_assignment(all_group_results: List[Tuple]) -> List[Dict]:
    """Solve global assignment using B&S 2008 posteriors"""

    # Collect all match hypotheses with their posteriors
    all_hypotheses = []

    for group_results, null_posterior in all_group_results:
        for hypothesis in group_results:
            hypothesis['group_null_posterior'] = null_posterior
            all_hypotheses.append(hypothesis)

    # Sort by posterior probability (globally)
    all_hypotheses.sort(key=lambda x: x['posterior_probability'], reverse=True)

    # Greedy assignment ensuring no source appears in multiple matches
    selected_matches = []
    used_sources = set()

    for hypothesis in all_hypotheses:
        # Create source identifiers
        source_ids = set((s['catalog_id'], s['source_id']) for s in hypothesis['sources'])

        # Check for conflicts with already selected matches
        if not (source_ids & used_sources):
            hypothesis['globally_selected'] = True
            selected_matches.append(hypothesis)
            used_sources.update(source_ids)
        else:
            hypothesis['globally_selected'] = False

    return selected_matches


def run_budavari_comprehensive_matching(spatial_groups: List[List[Dict]], 
                                    config: Dict, 
                                    photometric_distributions: Dict,
                                    pixel_densities: Dict,
                                    pixel_coverage: Dict) -> Tuple[pd.DataFrame, List[Dict]]:
    """Parallel comprehensive Bayesian matching"""

    print("Computing posteriors for all spatial groups...")

    # Separate multi-source groups from single-source groups
    multi_source_groups = [(group_id, group) for group_id, group in enumerate(spatial_groups) if len(group) >= 2]
    single_source_groups = [(group_id, group) for group_id, group in enumerate(spatial_groups) if len(group) == 1]
    
    print(f"Found {len(multi_source_groups)} multi-source groups and {len(single_source_groups)} isolated sources")

    # Prepare parallel tasks for multi-source groups only
    parallel_tasks = [
        (group_id, group, config, photometric_distributions, pixel_densities, pixel_coverage)
        for group_id, group in multi_source_groups
    ]

    print(f"Processing {len(parallel_tasks)} multi-source spatial groups with {config.get('n_cpus', 1)} CPU cores...")

    all_group_results = []

    if config.get('n_cpus', 1) > 1 and len(parallel_tasks) > 1:
        # Parallel processing
        with ProcessPoolExecutor(max_workers=config['n_cpus']) as executor:
            results = list(tqdm(
                executor.map(process_single_spatial_group, parallel_tasks),
                total=len(parallel_tasks),
                desc="B&S posterior calculation (parallel)"
            ))

        # Filter out None results
        all_group_results = [r for r in results if r is not None]
    else:
        # Serial processing (fallback)
        for task in tqdm(parallel_tasks, desc="B&S posterior calculation (serial)"):
            result = process_single_spatial_group(task)
            if result:
                all_group_results.append(result)

    # Add single-source groups as individual hypotheses (they don't need Bayesian matching)
    print(f"Adding {len(single_source_groups)} isolated sources as individual hypotheses...")
    for group_id, single_source_group in single_source_groups:
        source = single_source_group[0]  # Only one source in the group
        # Create a hypothesis for this isolated source
        isolated_hypothesis = {
            'group_id': group_id,
            'sources': [source],
            'n_catalogs': 1,
            'catalog_ids': [source['catalog_id']],
            'B_pos': 1.0,  # No positional uncertainty for single source
            'B_phot': 1.0,  # No photometric comparison for single source  
            'prior': 1.0,   # No density prior needed for single source
            'B_total': 1.0, # Total Bayes factor is 1
            'posterior_probability': 1.0,  # Certain to be itself
            'match_probability': 1.0,
            'log_posterior': 0.0,
            'posterior_odds': 1.0,
            'rank': 1,
            'is_best_match': True,
            'globally_selected': True,  # Always selected (no competition)
            'max_separation': 0.0  # No separation for single source
        }
        all_group_results.append(([isolated_hypothesis], 0.0))  # 0.0 null posterior for single sources

    # Create comprehensive DataFrame with ALL hypotheses (for diagnostic purposes)
    all_hypotheses = []
    for group_results, _ in all_group_results:
        all_hypotheses.extend(group_results)

    # Solve global assignment problem on ALL hypotheses
    print("Solving global source assignment...")
    selected_matches = solve_global_budavari_assignment(all_group_results)

    print(f"Generated {len(all_hypotheses)} total hypotheses, selected {len(selected_matches)} matches after global assignment")

    # NOW apply posterior probability threshold to final selected matches
    posterior_threshold = config.get('posterior_probability_threshold', 0.05)

    if posterior_threshold > 0:
        matches_before_filter = len(selected_matches)
        selected_matches = [
            m for m in selected_matches
            if m.get('posterior_probability', 0) >= posterior_threshold
        ]
        matches_after_filter = len(selected_matches)
        print(f"Applied posterior threshold {posterior_threshold}: {matches_before_filter} -> {matches_after_filter} matches")

    print(f"Generated {len(all_hypotheses)} total hypotheses, selected {len(selected_matches)} non-overlapping matches")

    return pd.DataFrame(all_hypotheses), selected_matches


def collect_unmatched_sources(catalogs: List[pd.DataFrame], matches: List[Dict]) -> List[Dict]:
    """Collect sources that weren't part of any match"""
    # Get all matched source IDs
    matched_source_ids = set()
    for match in matches:
        for source in match['sources']:
            matched_source_ids.add((source['catalog_id'], source['source_id']))

    # Collect unmatched sources
    unmatched_sources = []
    for cat_id, catalog in enumerate(catalogs):
        # Get all source IDs for this catalog that were matched
        matched_indices_this_cat = {sid for cid, sid in matched_source_ids if cid == cat_id}

        # Create boolean mask for unmatched sources
        all_indices = set(catalog.index)
        unmatched_indices = all_indices - matched_indices_this_cat

        if len(unmatched_indices) == 0:
            continue

        # Filter catalog to unmatched sources only
        unmatched_df = catalog.loc[list(unmatched_indices)].copy()

        # Add metadata columns
        unmatched_df['catalog_id'] = cat_id
        unmatched_df['source_id'] = unmatched_df.index
        unmatched_df['original_index'] = unmatched_df.index

        # Convert to list of dicts (much faster than iterrows)
        unmatched_list = unmatched_df.to_dict('records')
        unmatched_sources.extend(unmatched_list)

    return unmatched_sources


def build_single_catalog_histogram(catalog: pd.DataFrame, mag_columns: List[str], n_bins: int = 50) -> Dict:
    """Build histogram for single catalog magnitude distribution - VECTORIZED

    FIXED 2025-11-29: Replaced .iterrows() with vectorized column extraction
    Performance improvement: 100-300× faster for large catalogs (1M+ sources)
    """
    # VECTORIZED: Extract all magnitude columns at once
    measurements = []
    for col in mag_columns:
        if col in catalog.columns:
            # Vectorized extraction: 100-300× faster than iterrows()
            valid_mags = catalog[col].dropna().values
            measurements.extend(valid_mags)

    if not measurements or len(measurements) == 0:
        return None

    measurements = np.array(measurements)

    # Filter out non-finite values (inf, nan) if any slipped through
    measurements = measurements[np.isfinite(measurements)]

    if len(measurements) == 0:
        return None

    try:
        hist, bins = np.histogram(measurements, bins=n_bins, density=True)
    except ValueError:
        return None

    return {
        'hist': hist,
        'bins': bins,
        'n_samples': len(measurements),
        'min_val': measurements.min(),
        'max_val': measurements.max()
    }



def compute_q_distribution_from_matches(spatial_groups: List[List[Dict]], cat1_id: int, cat2_id: int, config: Dict) -> Dict:
    """Extract q(m) from spatially matched sources only"""
    q_data = []

    for group in tqdm(spatial_groups, desc=f"Computing q-dist cats {cat1_id}-{cat2_id}"):
        # Early filter: skip groups without both required catalogs
        group_catalog_ids = {s['catalog_id'] for s in group}
        if cat1_id not in group_catalog_ids or cat2_id not in group_catalog_ids:
            continue

        cat1_sources = [s for s in group if s['catalog_id'] == cat1_id]
        cat2_sources = [s for s in group if s['catalog_id'] == cat2_id]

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

    # Get minimum separation for random pairs
    angular_resolutions = config.get('angular_resolutions')
    search_radius_multiplier = config.get('search_radius_multiplier', 2.0)
    random_pair_separation_multiplier = config.get('random_pair_separation_multiplier', 2.5)
    search_radius_arcsec = search_radius_multiplier * max(angular_resolutions)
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

        coord1 = SkyCoord(cat1_coords[:, 0]*u.deg, cat1_coords[:, 1]*u.deg, frame='icrs')
        coord2 = SkyCoord(cat2_coords[:, 0]*u.deg, cat2_coords[:, 1]*u.deg, frame='icrs')
        separations = coord1.separation(coord2).arcsecond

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

def precompute_all_photometric_distributions(catalogs: List[pd.DataFrame], config: Dict, healpix_surface: Dict, pixel_densities: Dict, spatial_groups: List[List[Dict]]) -> Dict:
    """Pre-compute q(m) and n(m) using efficient total-q approach"""
    distributions = {'q': {}, 'n': {}}
    N = len(catalogs)
    total_pairs = N * (N - 1) // 2

    if total_pairs == 0:
        return distributions

    print("Computing photometric distributions using q(m) from matches and n(m) from random pairs...")
    catalog_pairs = [(i, j) for i in range(N) for j in range(i+1, N)]

    for cat1_id, cat2_id in tqdm(catalog_pairs, desc="Computing photometric distributions"):
        # Compute q(m) from spatial matches
        q_dist = compute_q_distribution_from_matches(spatial_groups, cat1_id, cat2_id, config)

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

    cmap_obj = plt.cm.get_cmap(cmap_name)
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

def round_for_json(values: List, decimals: int = 5) -> List:
    """
    Round numeric values for JSON serialization to save space.
    Preserves None values as None (will become null in JSON).

    Args:
        values: List of values (floats, ints, or None)
        decimals: Number of decimal places to round to (default: 5)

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
        is_magnitude: If True, average in flux space; if False, simple weighted average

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
        # Linear average for flux values
        return float(np.sum(weights * values))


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


def build_close_call_set(all_hypotheses_df: pd.DataFrame, threshold: float = 0.1) -> set:
    """
    Build a set of sources that had rejected matches (posterior < threshold).

    For sources that end up unmatched, this allows flagging those that had potential matches
    below the threshold as 'UNSURE'. Details can be recovered from all_hypotheses.csv.

    Args:
        all_hypotheses_df: DataFrame with all generated hypotheses
        threshold: Main posterior threshold (matches below this are rejected)

    Returns:
        Set of (catalog_id, source_id) tuples for sources with rejected matches
    """
    if all_hypotheses_df is None or len(all_hypotheses_df) == 0:
        return set()

    # Find all rejected hypotheses: posterior < threshold
    close_calls = all_hypotheses_df[
        all_hypotheses_df['posterior_probability'] < threshold
    ]

    if len(close_calls) == 0:
        return set()

    # Build set of sources that had rejected matches
    close_call_set = set()

    for _, row in close_calls.iterrows():
        sources = row['sources']

        # Parse sources if string
        if isinstance(sources, str):
            sources = json.loads(sources)

        # Add each source in this hypothesis to the set
        for source in sources:
            cat_id = int(source['catalog_id'])
            source_id = source.get('original_index', source.get('source_id', -1))
            if source_id is not None:
                source_id = int(source_id)
            close_call_set.add((cat_id, source_id))

    return close_call_set


def create_unified_catalog(matches: List[Dict], unmatched_sources: List[Dict], config: Dict,
                           close_call_set: set = None) -> pd.DataFrame:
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

    # Build mapping: (column_name, catalog_id) -> error_column_name
    col_error_mapping = {}
    for cat_id, (cols, err_cols) in enumerate(zip(output_columns, output_column_errors)):
        for i, col in enumerate(cols):
            if i < len(err_cols) and err_cols[i]:
                col_error_mapping[(col, cat_id)] = err_cols[i]

    # Determine which columns are likely magnitudes vs fluxes
    # Heuristic: columns with 'flux' in name (case-insensitive) are fluxes
    flux_columns = set()
    for col in col_to_catalogs.keys():
        if 'flux' in col.lower():
            flux_columns.add(col)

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
            # Fallback to simple mean
            ra_wmean = float(np.mean(ras))
            dec_wmean = float(np.mean(decs))
            pos_error_wmean = float(np.mean(pos_errors))
        else:
            ra_wmean = float(np.sum(weights * ras) / sum_weights)
            dec_wmean = float(np.sum(weights * decs) / sum_weights)
            pos_error_wmean = float(1.0 / np.sqrt(sum_weights))

        # Build origin and coordinate arrays (ordered by catalog_id)
        origin = [int(s['catalog_id']) for s in sources_sorted]
        ra_all = [float(s['ra']) for s in sources_sorted]
        dec_all = [float(s['dec']) for s in sources_sorted]

        # Assign quality tier based on posterior and n_way
        posterior = match.get('posterior_probability')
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
            'positional_bf': match.get('B_pos'),
            'photometric_bf': match.get('B_phot'),
            'density_prior': match.get('prior'),
            'quality_tier': quality_tier,
            'rank': match.get('rank', 1),
            'group_id': match.get('group_id', -1),
            'globally_selected': match.get('globally_selected', True),
            'origin': json.dumps(origin),
        }

        # Build source lookup by catalog_id
        source_by_cat = {s['catalog_id']: s for s in sources}
        pos_errors_dict = {s['catalog_id']: s['pos_error'] for s in sources}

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
                # Store as JSON array (round floats to 5 decimals)
                row[col_name] = json.dumps(round_for_json(values))
                row[f'{col_name}_origin'] = json.dumps(value_origins)

                # Calculate weighted average (filter out None values)
                valid_indices = [i for i, v in enumerate(values) if v is not None]
                if valid_indices:
                    valid_values = [values[i] for i in valid_indices]
                    valid_errors = [errors[i] for i in valid_indices]
                    valid_origins = [value_origins[i] for i in valid_indices]

                    is_magnitude = col_name not in flux_columns
                    avg_value = compute_flux_weighted_average(
                        valid_values, valid_errors, valid_origins,
                        averaging_fallback, catalog_weights, pos_errors_dict,
                        is_magnitude=is_magnitude
                    )
                    # Round to 5 decimals for consistency
                    row[f'{col_name}_avg'] = round(avg_value, 5) if avg_value is not None else None
                else:
                    row[f'{col_name}_avg'] = None

        unified_rows.append(row)

    # Process unmatched sources
    for i, source in enumerate(unmatched_sources):
        object_id = f"LYRA_U_{i+1:06d}"
        cat_id = int(source['catalog_id'])

        # Check for close-call matches (source had rejected hypotheses)
        source_id = source.get('original_index', source.get('source_id', -1))
        if source_id is not None:
            source_id = int(source_id)
        has_rejected_match = (cat_id, source_id) in close_call_set

        # Single source: weighted mean = source itself
        row = {
            'source_name': object_id,
            'ra': float(source['ra']),
            'dec': float(source['dec']),
            'pos_error': float(source['pos_error']),
            'ra_all': json.dumps([round(float(source['ra']), 5)]),
            'dec_all': json.dumps([round(float(source['dec']), 5)]),
            'n_catalogs': 1,
            'max_separation_arcsec': 0.0,
            'bayes_factor': None,
            'posterior_prob': None,
            'positional_bf': None,
            'photometric_bf': None,
            'density_prior': None,
            'quality_tier': 'UNSURE' if has_rejected_match else None,
            'rank': 1,
            'group_id': -1,  # Unmatched source has no group
            'globally_selected': True,
            'origin': json.dumps([cat_id]),
        }

        # Process output columns for single source
        for col_name, cat_ids_with_col in col_to_catalogs.items():
            if cat_id in cat_ids_with_col:
                val = source.get(col_name)
                if val is not None and not (isinstance(val, float) and np.isnan(val)):
                    row[col_name] = json.dumps([round(float(val), 5)])
                    row[f'{col_name}_origin'] = json.dumps([cat_id])
                    row[f'{col_name}_avg'] = round(float(val), 5)

        unified_rows.append(row)

    return pd.DataFrame(unified_rows)


def save_results(unified_catalog: pd.DataFrame, all_hypotheses_df: pd.DataFrame, config: Dict, log_conversions: List[str] = None):
    """Save unified catalog and all hypotheses (Parquet primary, optional CSV)"""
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

    # Save all hypotheses for detailed analysis (Parquet primary)
    if all_hypotheses_df is not None and len(all_hypotheses_df) > 0:
        hypotheses_parquet = output_dir / 'all_hypotheses.parquet'
        all_hypotheses_df.to_parquet(hypotheses_parquet, index=False)
        print(f"Saved {len(all_hypotheses_df)} match hypotheses to {hypotheses_parquet}")

        # Optional CSV export
        if export_csv:
            hypotheses_csv = output_dir / 'all_hypotheses.csv'
            all_hypotheses_df.to_csv(hypotheses_csv, index=False)
            print(f"Saved CSV copy to {hypotheses_csv}")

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
        if all_hypotheses_df is not None:
            f.write(f"Total hypotheses generated: {len(all_hypotheses_df)}\n")
        if log_conversions:
          f.write(f"\nMagnitude Log Conversions:\n")
          for conversion in log_conversions:
              f.write(f"  {conversion}\n")

    print(f"Saved execution log to {log_file}")


# ================== MAIN PIPELINE ================== 

def run_lyra_pipeline(config: Dict) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Run complete LyRA matching pipeline"""
    print(f"\n{'='*60}")
    print(f"LyRA v2.1 - Bayesian Multi-Catalog Matching")
    print(f"{'='*60}")
    
    start_time = time.time()
    source_dtype = create_source_dtype(config)
    
    # Step 1: Load catalogs
    print("\n1. Loading catalogs...")
    catalogs, log_conversions = load_catalogs(config)
    print(f"Catalog loaded ✅")    
    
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
    spatial_groups = create_all_spatial_groups(healpix_surface, config, pixel_densities)
    print(f"Created {len(spatial_groups)} spatial groups ✅") 

    # Step 5: Pre-compute photometric distributions
    print("\n5. Pre-computing photometric distributions...")
    photometric_distributions = precompute_all_photometric_distributions(catalogs, config, healpix_surface, pixel_densities, spatial_groups)
    print(f"Built distributions for {len(photometric_distributions['q'])} catalog pairs ✅")
    save_diagnostics_and_plots(config, photometric_distributions, spatial_groups, catalogs)
 
    # Step 6: Bayesian matching
    print("\n6. Running Bayesian matching...") 
    all_hypotheses_df, bayesian_matches = run_budavari_comprehensive_matching(spatial_groups, config, photometric_distributions, pixel_densities, pixel_coverage)
    # Resolve overlapping sources from extent-limited grouping  
    selected_matches = resolve_overlapping_matches(bayesian_matches)

    # Step 7: Collect unmatched sources
    print("\n7. Collecting unmatched sources...")
    unmatched_sources = collect_unmatched_sources(catalogs, selected_matches)
    print(f"Found {len(unmatched_sources)} unmatched sources")

    # Step 8: Generate outputs
    print("\n8. Generating unified catalog...")
    # Build close-call set for flagging unmatched sources with rejected matches
    threshold = config.get('posterior_probability_threshold', 0.1)
    close_call_set = build_close_call_set(all_hypotheses_df, threshold=threshold)
    if close_call_set:
        print(f"  Found {len(close_call_set)} sources with rejected matches (p < {threshold})")
    unified_catalog = create_unified_catalog(selected_matches, unmatched_sources, config, close_call_set)
    print(f"Created unified catalog with {len(unified_catalog)} objects")
    print("\nSaving results...")
    save_results(unified_catalog, all_hypotheses_df, config, log_conversions)
    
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
    
    return unified_catalog, all_hypotheses_df


def resolve_overlapping_matches(all_matches):
    """
    Resolve sources that appear in multiple groups by selecting best match.
    Called after Bayesian matching completes.
    """
    if not all_matches:
        return []

    # Group matches by source
    source_to_matches = defaultdict(list)

    for match in all_matches:
        for source in match.get('sources', []):
            source_key = (source['catalog_id'], source['source_id'])
            source_to_matches[source_key].append(match)

    # Resolve conflicts by selecting highest posterior probability
    unique_matches = []
    processed_sources = set()

    for source_key, candidate_matches in source_to_matches.items():
        if source_key in processed_sources:
            continue

        # Select best match (highest posterior probability)
        best_match = max(candidate_matches, key=lambda m: m.get('posterior_probability', 0))
        unique_matches.append(best_match)

        # Mark all sources in this match as processed
        for source in best_match.get('sources', []):
            key = (source['catalog_id'], source['source_id'])
            processed_sources.add(key)

    print(f"Deduplication: {len(all_matches)} -> {len(unique_matches)} matches")
    return unique_matches

# ================== READ COMMAND LINE ARGUMENTS AND START PIPELINE ================== 
# remember to run csv_to_parquet.py first to convert CSV files to Parquet

def main():
    parser = argparse.ArgumentParser(
        description='LyRA v2.1 - Bayesian Multi-Catalog Astronomical Source Matching',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=""" python lyra.py --help for more information."""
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
        unified_objects, all_hypotheses_df = run_lyra_pipeline(config)
    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)

if __name__ == "__main__":
    main()