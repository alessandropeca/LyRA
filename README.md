# LyRA v2.1

**Likelihood Ratio for Astronomical catalogs** - A Bayesian framework for probabilistic cross-matching of multi-wavelength astronomical catalogs.

## Overview

LyRA performs probabilistic source association across multiple astronomical catalogs using Bayesian inference. It handles heterogeneous position uncertainties, incorporates local source density priors, and supports optional photometric evidence.

### Key Features

- **Bayesian Matching**: Computes posterior probabilities for all possible source associations
- **Multi-Catalog Support**: Matches across 2 to 100+ catalogs simultaneously
- **Position Uncertainty Handling**: Properly weights sources by measurement precision
- **Scalable**: HEALPix spatial indexing with hierarchical hypothesis generation
- **Quality Classification**: SECURE/RELIABLE/POSSIBLE/UNSURE tiers for easy filtering

## Installation

```bash
pip install numpy pandas astropy astropy-healpix pyyaml scipy tqdm scikit-learn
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
probability_threshold: 0.1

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

### Quality Tiers

| Tier | Description |
|------|-------------|
| SECURE | High confidence (posterior >= 0.9 or multi-catalog with p >= 0.5) |
| RELIABLE | Good match (posterior >= 0.5 or multi-catalog with p >= 0.1) |
| POSSIBLE | Marginal 2-way match (posterior >= 0.1) |
| UNSURE | Unmatched but had potential associations below threshold |

## Configuration Options

| Parameter | Description | Default |
|-----------|-------------|---------|
| `probability_threshold` | Minimum posterior for accepted matches | 0.1 |
| `matching_method` | `"pineau2017"` or `"budavari2008"` | `"pineau2017"` |
| `healpix_nside` | HEALPix resolution (higher = finer) | 512 |
| `n_cpus` | Number of parallel workers | 4 |

See `config.yaml` for a complete example with all parameters.

## Scientific Background

LyRA implements the Bayesian cross-matching frameworks from:

- **Pineau et al. (2017)**, A&A, 597, A89 - Joint position likelihood for n-way matches
- **Budavari & Szalay (2008)**, ApJ, 679, 301 - Original Bayesian framework
- **Sutherland & Saunders (1992)**, MNRAS, 259, 413 - Likelihood ratio methodology

The matching probability for each hypothesis is:

```
P(match | data) = B_total / (1 + sum(B_i))

where B_total = B_pos x B_phot x prior
```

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

For detailed implementation notes, mathematical framework, and architecture details, see the local documentation files.

## License

MIT License

## Citation

If you use LyRA in your research, please cite the underlying methodology papers listed above.
