# LyRA v2.1

**Likelihood Ratio for Astronomical catalogs** - A Bayesian framework for probabilistic cross-matching of multi-wavelength astronomical catalogs.

## Overview

LyRA performs probabilistic source association across multiple astronomical catalogs using Bayesian inference. It handles heterogeneous position uncertainties, incorporates local source density priors, and supports optional photometric evidence.

### Key Features

- **Bayesian Matching**: Computes posterior probabilities for all possible source associations
- **Multi-Catalog Support**: Matches across 2 to 100+ catalogs simultaneously
- **Position Uncertainty Handling**: Properly weights sources by measurement precision, with per-catalog-pair search radii
- **Scalable**: HEALPix spatial indexing with hierarchical hypothesis generation, pre-indexed photometric distributions, and memory-efficient parallelism (works on Linux and macOS with any number of CPUs)
- **Quality Classification**: SECURE/RELIABLE/POSSIBLE/UNSURE tiers for easy filtering
- **Reproducible**: with `random_seed` set, two runs on identical input produce byte-identical output (deterministic tie-breaking + seeded sampling), even under parallel execution

## Installation

```bash
pip install numpy pandas astropy astropy-healpix pyyaml scipy tqdm matplotlib
```

## Quick Start

1. **Create a configuration file** (`config.yaml`):

```yaml
catalog_files:
  - path/to/catalog1.csv
  - path/to/catalog2.csv
  - path/to/catalog3.csv

ra_columns: [RA, ra, RAJ2000]
dec_columns: [DEC, dec, DEJ2000]
position_errors: [1.0, 0.1, 0.5]  # arcseconds (or column names)

angular_resolutions: [15, 1, 2]   # arcseconds
posterior_probability_threshold: 0.1

n_cpus: 4
```

2. **Run the matching**:

```bash
python lyra_main.py config.yaml
```

3. **Check results** in the `results/` directory.

## Output

| File | Description |
|------|-------------|
| `lyra_catalog.parquet` | Unified catalog with matches and unmatched sources |
| `all_hypotheses.parquet` | All evaluated hypotheses for statistical analysis |
| `execution_log.txt` | Processing details and statistics |
| `hypothesis_encoded_ids.bin` / `hypothesis_offsets.bin` / `hypothesis_ids_meta.json` | Row-aligned with `all_hypotheses.parquet`: the source IDs each hypothesis contains, for post-hoc conflict-set analysis. Written when `persist_hypothesis_source_ids: true` (default). |

### Quality Tiers

| Tier | Description |
|------|-------------|
| SECURE | High confidence (posterior >= 0.9 or multi-catalog with p >= 0.5) |
| RELIABLE | Good match (posterior >= 0.5 or multi-catalog with p >= 0.1) |
| POSSIBLE | Marginal 2-way match (posterior >= 0.1) |
| UNSURE | Unmatched, but at least one cross-catalog association was evaluated for it and none was accepted |

The UNSURE flag is **structural** — it carries no threshold. An unmatched single-catalog source is tiered UNSURE when it appeared in at least one multi-source hypothesis that the global assignment did not accept; an unmatched source with no `quality_tier` at all was never considered against any cross-catalog counterpart (isolated). `quality_tier` for matched rows is computed from `relative_prob` (each hypothesis's odds normalized only against hypotheses it actually conflicts with — shares a source with — not the whole spatial group). The output also carries `posterior_prob` (group-normalized, used internally to rank competing hypotheses during greedy assignment) for reference; the two agree when a match has no competing sub-hypotheses and can otherwise differ.

## Configuration Options

| Parameter | Description | Default |
|-----------|-------------|---------|
| `posterior_probability_threshold` | Minimum posterior for accepted matches | `1e-50` |
| `min_bayes_factor_threshold` | Early-exit threshold for Bayes factor computation | `1e-30` |
| `healpix_nside` | HEALPix resolution (higher = finer) | `512` |
| `n_cpus` | Number of parallel workers | `4` |
| `search_radius_multiplier` | k-sigma multiplier for per-catalog-pair search radii | `3.0` |
| `spatial_group_extent_multiplier` | Max allowed group extent as multiple of search radius | `2.5` |
| `hypothesis_exhaustive_threshold` | Group size below which exhaustive enumeration is used | `20` |
| `hypothesis_quality_percentile` | Keep top X% hypotheses by quality score | `50` |
| `knn_k` | K-nearest neighbours for symmetric KNN hypothesis strategy | `10` |
| `max_hypotheses_per_group` | Hard cap on hypotheses generated per spatial group | `100000` |
| `smart_catalog_selection_threshold` | Activate hierarchical matching for groups with more than N catalogs | `6` |
| `use_catalog_ids` | Use real catalog IDs in `source_id_all` output column | `false` |
| `id_columns` | Column name per catalog for real IDs (one per catalog, `null` = row index) | `[null, ...]` |
| `exact_coordinate_match_override` | Force-match sources with near-identical coordinates when density prior dominates | `true` |
| `exact_coordinate_match_override_radius` | Separation threshold in arcsec for the coordinate override | `0.0001` |
| `export_hypotheses_csv` | Export `all_hypotheses.csv` in addition to parquet (can be 100 GB+ for large runs) | follows `export_csv` |
| `matching_chunk_size` | Spatial groups per chunk during matching (lower = less RAM) | `50000` |
| `memory_guard_gb` | Minimum available RAM (GB) before graceful shutdown (Linux only) | `20.0` |
| `persist_hypothesis_source_ids` | Write `hypothesis_encoded_ids.bin`/`hypothesis_offsets.bin`/`hypothesis_ids_meta.json` alongside `all_hypotheses.parquet`, preserving the hypothesis-level conflict graph for post-hoc analysis without a full re-run. Instrumentation only — cannot change any matching result. | `true` |
| `random_seed` | Seed for all sampling; ensures byte-identical reproducible runs | `42` |

> **Reproducibility note:** With `random_seed` set, two runs on the same input produce byte-identical output. Determinism is enforced in two places: (1) the global greedy match assignment breaks posterior ties with a collision-resistant signature of each hypothesis's full source-id set (rather than the non-deterministic parallel-worker completion order), and (2) both the parent and worker RNGs are seeded so the photometric q(m)/n(m) sampling is fixed. Without a `random_seed`, the photometric sampling varies run-to-run by ±1-2 matches.

> **Server note:** `n_cpus` can be set to the full core count of the machine. Before workers are forked, shared read-only data (photometric distributions, pixel densities, pixel coverage) is serialized to a temp pickle file and freed from the parent — each worker loads its own copy from disk. This avoids Python refcount-triggered COW page duplication that would otherwise inflate RAM by ~100 GB at 100+ catalogs. Accumulators during the matching phase write to binary temp files instead of growing Python lists in the parent. Catalogs and spatial groups are also cached to disk before the matching phase and loaded in chunks, keeping peak RAM bounded. On Linux, a memory guard thread monitors `/proc/meminfo` and triggers graceful shutdown if available RAM drops below the `memory_guard_gb` threshold. Worker processes are protected against orphaning via `PR_SET_PDEATHSIG`.

See `config.yaml` for a complete example with all parameters.

## Scientific Background

LyRA implements a Bayesian cross-matching framework combining:

- **Pineau et al. (2017)**, A&A, 597, A89 - Position likelihood calculation (chi-squared from weighted mean)
- **Budavari & Szalay (2008)**, ApJ, 679, 301 - Bayesian framework, dimensionless posteriors
- **Sutherland & Saunders (1992)**, MNRAS, 259, 413 - Likelihood ratio methodology

All quantities are **dimensionless** for any number of catalogs n >= 2:

```
B_n   = B_pos × [Ω/(4π)]^(n-1)       dimensionless position Bayes factor
λ     = Ω × geo × ∏ρ_i               dimensionless spurious rate
odds  = B_n × B_phot / λ              dimensionless odds ratio
P(H_i) = odds_i / (1 + Σ odds_j)     proper probability in [0,1]
```

B_pos evaluated in radians is the Budavári & Szalay all-sky Bayes factor; the [Ω/(4π)]^(n-1) factor rescales its uniform position prior from the full sphere to the HEALPix pixel, consistent with λ being built from per-pixel densities. The odds (stored as `B_total`) are the **posterior odds** against the null — the 1/λ factor is the prior odds (prior match probability 1/(1+λ)). Match acceptance tests the group-independent `match_probability = odds/(1+odds)`, while the group-normalized `posterior_probability = odds_i/(1+Σ odds_j)` ranks competing hypotheses.

See `THEORY_GUIDE.md` for a detailed derivation and worked examples.

## Example Use Case

Cross-matching X-ray, infrared, and mid-infrared surveys (e.g., Stripe 82 field):

```yaml
catalog_files:
  - S82-XL_XRAY.csv       # X-ray (large errors ~15")
  - VHS_infrared.csv       # Near-IR (precise ~0.1")
  - SPIES_midinfrared.csv  # Mid-IR (moderate ~0.5")

position_errors: [POS_ERR, 0.1, 0.5]
angular_resolutions: [15, 1, 2]
```

## Documentation

- **`THEORY_GUIDE.md`** - Complete mathematical framework with derivations and worked examples
- **`changes_log.md`** - Detailed log of all code modifications

## License

MIT License

## Citation

If you use LyRA in your research, please cite the underlying methodology papers listed above.
