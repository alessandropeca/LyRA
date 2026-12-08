# LyRA v2.1

A Bayesian framework for probabilistic cross-matching of multi-wavelength astronomical catalogs.

LyRA has grown over a few iterations. It started as LYR (Nanni et al. 2020; Peca et al. 2021), which then evolved into [LyRA-2cat](https://github.com/alessandropeca/LyRA-2cat), built to match two catalogs at a time. This repository holds the next step, LyRA v2.1, which matches many catalogs at once. It is the version we used to build AGN-DB v1.0, and to keep things simple we just call it "LyRA" in the paper and in everything related to AGN-DB.

> **If you use LyRA, please cite** Peca et al. (2026), *AGN-DB: A Unified Multi-Wavelength Database of Active Galactic Nuclei*, [arXiv:2609.04322](https://arxiv.org/abs/2609.04322). See [Citation](#citation) for the BibTeX entry.

## Overview

LyRA performs probabilistic source association across multiple astronomical catalogs using Bayesian inference. It handles heterogeneous position uncertainties, incorporates local source density priors, and supports optional photometric evidence.

### Key Features

- **Bayesian Matching**: Computes posterior probabilities for all possible source associations
- **Multi-Catalog Support**: Matches across 2 to 100+ catalogs simultaneously
- **Position Uncertainty Handling**: Properly weights sources by measurement precision, with per-catalog-pair search radii
- **Scalable**: HEALPix spatial indexing with hierarchical hypothesis generation, pre-indexed photometric distributions, and memory-efficient parallelism (works on Linux and macOS with any number of CPUs)
- **Quality Classification**: SECURE/RELIABLE/POSSIBLE/UNSURE tiers for easy filtering
- **Post-Greedy Reattach** (optional): recovers sources the framework correctly but unhelpfully orphans when one catalog's position error is far larger than the others'
- **Reproducible**: with `random_seed` set, two runs on identical input produce byte-identical output (deterministic tie-breaking + seeded sampling), even under parallel execution

## Installation

```bash
pip install numpy pandas astropy astropy-healpix pyyaml scipy pyarrow tqdm matplotlib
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
magnitude_columns: [[], [], []]   # per-catalog columns for photometric evidence ([] = none)
posterior_probability_threshold: 0.1

n_cpus: 4
```

Each catalog is a `.parquet` or `.csv` file with RA/Dec in decimal degrees. Every per-catalog list must have one entry per file, in the same order as `catalog_files`.

2. **Run the matching**:

```bash
python lyra_main.py config.yaml
```

LyRA prints the settings and asks `Proceed with these settings? (Y/n)`. For batch jobs, set `auto_accept_timeout:` (seconds) to continue automatically when no answer is given.

3. **Check results** in the `results/` directory.

4. **Optional — self-consistent prior completeness** (Budavári & Szalay 2008, Sect. V.3). After a run (with `persist_hypothesis_source_ids: true`, the default), estimate the completeness f per catalog set from the stored hypotheses, without re-running LyRA:

```bash
python estimate_prior_completeness.py --config config.yaml   # writes <output_dir>/prior_completeness.json
```

Catalog sets with at least 20 accepted associations get their own f (Poisson precision better than 0.1 dex); the others share one f per number of catalogs, measured from all of them together. With `density_estimator: split` the script uses the local densities LyRA wrote to `<output_dir>/source_local_density.parquet`.

Set `prior_completeness_file:` to that JSON and re-run LyRA; the report says whether the re-run is needed (it warns when more than 0.5% of matched entries would change). Uses `numba` if installed, else pure Python.

5. **Optional — quality flags**, after the final LyRA run. Adds flag columns to `lyra_catalog.parquet` in place (and to its `lyra_catalog.csv` copy, if present); use `--out` to write a separate file instead:

```bash
python quality_flags.py --config config.yaml
```

| Column | Meaning |
|--------|---------|
| `match_quality_tier` | `quality_tier` in lower case; untiered sources → `isolated` |
| `match_probability` | `bayes_factor / (1 + bayes_factor)`; NaN for unmatched sources |
| `match_probability_relative` | `relative_prob` |
| `astrometry_attached` | the post-greedy reattach added a source to this match |
| `in_galactic_plane` | \|b\| < `--b-cut` (default 10°) |
| `close_intra_dup_arcsec` / `close_intra_dup_partner` | separation to, and row index of, the nearest other row within `--dup-radius` (default 1″) sharing an input catalog |

A same-catalog neighbour well inside the catalog's position error usually means the input lists the object twice (LyRA removes only exact-coordinate duplicates); at larger separations it can be a genuine close pair, so choose the cut per catalog.

## Output

| File | Description |
|------|-------------|
| `lyra_catalog.parquet` | Unified catalog with matches and unmatched sources |
| `all_hypotheses.parquet` | All evaluated hypotheses for statistical analysis |
| `execution_log.txt` | Processing details and statistics |
| `source_local_density.parquet` | Local density ρ_i of every input source. Written when `density_estimator: split`. |
| `hypothesis_encoded_ids.bin` / `hypothesis_offsets.bin` / `hypothesis_ids_meta.json` | Row-aligned with `all_hypotheses.parquet`: the source IDs each hypothesis contains, for post-hoc conflict-set analysis. Written when `persist_hypothesis_source_ids: true` (default). |

### Quality Tiers

| Tier | Description |
|------|-------------|
| SECURE | High confidence (p >= 0.9, or p >= 0.5 with 3+ catalogs) |
| RELIABLE | Good match (p >= 0.5, or p >= 0.1 with 3+ catalogs) |
| POSSIBLE | Marginal 2-way match (p >= 0.1) |
| UNSURE | Unmatched, but at least one cross-catalog association was evaluated for it and none was accepted |

Here `p` is the conflict-set relative probability (`relative_prob`), not the group-normalized posterior. An unmatched single-catalog source is tiered UNSURE when it appeared in at least one multi-source hypothesis with `match_probability >= unsure_min_match_probability` (default 0.1) and no association containing it was accepted (accepted = passed `acceptance_threshold`); an unmatched source with no `quality_tier` had no credible cross-catalog candidate (isolated). The criterion is evidence-based, so the label does not depend on the search radius. `quality_tier` for matched rows is computed from `relative_prob` (each hypothesis's odds normalized only against hypotheses it actually conflicts with — shares a source with — not the whole spatial group). The output also carries `posterior_prob` (group-normalized, used internally to rank competing hypotheses during greedy assignment) for reference; the two agree when a match has no competing sub-hypotheses and can otherwise differ.

## Configuration Options

Defaults below are what LyRA uses when a key is **absent** from your config.
The bundled `config.yaml` deliberately sets tuned values that differ from
several of these; it is the better starting point for a real run.

### Thresholds

| Parameter | Description | Default |
|-----------|-------------|---------|
| `posterior_probability_threshold` | Legacy single knob; supplies the fallback for the three keys below | `0.05` |
| `acceptance_threshold` | Minimum `match_probability` for an accepted match | inherits above |
| `photo_skip_threshold` | Skip photometric evaluation when position-only evidence is already hopeless | inherits above |
| `unsure_threshold` | **Retired** — replaced by `unsure_min_match_probability`; accepted but ignored | — |
| `unsure_min_match_probability` | Minimum `match_probability` a rejected candidate must reach to make its sources UNSURE | `0.1` |
| `prior_completeness` | Prior completeness f: true-association density ρ* = f × min(ρ_i). `1.0` = every source of the sparsest catalog has a counterpart (upper bound) | `1.0` |
| `prior_completeness_file` | Optional JSON table of f per catalog set (keys = catalog file names); overrides `prior_completeness` | none |
| `density_estimator` | Local density ρ_i of the prior: `pixel` (sources in the HEALPix pixel / pixel area) or `split` (adaptive cell, split while the sub-pixel counts reject uniformity) | `pixel` in code, `split` in `config.yaml` |
| `density_split_p` | Significance of the uniformity test for a split (`split` only) | `0.0027` (3σ) |
| `density_cap_factor` | Smallest cell side, in units of the catalog's median positional error (`split` only) | `10.0` |
| `min_bayes_factor_threshold` | Early-exit floor on positional B_pos | `1e-6` |

### Spatial grouping and parallelism

| Parameter | Description | Default |
|-----------|-------------|---------|
| `healpix_nside` | HEALPix resolution (higher = finer pixels) | `512` |
| `n_cpus` | Parallel workers | all cores |
| `search_radius_multiplier` | k-sigma multiplier for per-catalog-pair search radii | `4.0` |
| `spatial_group_extent_multiplier` | Max group extent as a multiple of the search radius | `2.5` |
| `matching_chunk_size` | Spatial groups per chunk during matching (lower = less RAM) | `50000` |
| `memory_guard_gb` | Available-RAM floor before graceful shutdown (Linux only) | `20.0` |

### Hypothesis generation

| Parameter | Description | Default |
|-----------|-------------|---------|
| `hypothesis_exhaustive_threshold` | Group size up to which enumeration is exhaustive | `20` |
| `hypothesis_quality_percentile` | Keep top X% of hypotheses by quality score | `50` |
| `knn_k` | K-nearest neighbours for the symmetric KNN strategy | `10` |
| `max_hypotheses_per_group` | Hard cap per spatial group | `100000` |
| `smart_catalog_selection_threshold` | Use incremental hypothesis building above this catalog count | `6` |
| `max_n_way_match` | Safety ceiling on catalogs per hypothesis; growth normally stops on its own when log B_pos no longer improves | `100` |
| `candidates_per_catalog` | Candidates harvested per catalog per anchor | `3` |
| `hypothesis_swap_max_iterations` | Swap-refinement passes (`0` disables) | `5` |
| `emit_intermediate_hypotheses` | Emit every growth-step prefix, so tight sub-clusters can compete on their own | `true` |

### Astrometric coincidence reattach (post-greedy)

Optional domain-knowledge pass that runs after the global assignment. See
`THEORY_GUIDE.md` §7.4 for why it exists and what it does not claim to be.

| Parameter | Description | Default |
|-----------|-------------|---------|
| `astrometric_coincidence_reattach` | Enable the pass | `false` |
| `astrometric_coincidence_relaxed_threshold` | Outer separation ceiling in arcsec; never attach beyond it | `0.1` |
| `astrometric_coincidence_mahalanobis_threshold` | Accept when `d = sep / sqrt(sigma_a^2 + sigma_b^2)` is below this | `1.5` |
| `astrometric_coincidence_consolidate_max_n_cats` | Consolidate matches with at most this many catalogs into larger ones (`0` disables) | `2` |

Attached and consumed associations are flagged in the output
(`astrometric_coincidence_attached_sources`, `consumed_subhypothesis_evidence`),
so framework-derived and override-derived matches stay separable.

### Output and reproducibility

| Parameter | Description | Default |
|-----------|-------------|---------|
| `exact_coordinate_match_override` | Floor the odds for shared-astrometry duplicates whose separation is below the radius below | `true` |
| `exact_coordinate_match_override_radius` | Separation threshold in arcsec for that override | `0.001` |
| `use_catalog_ids` | Use real catalog IDs in the `source_id_all` column | `false` |
| `id_columns` | ID column per catalog (`null` = row index) | `[null, ...]` |
| `export_csv` | Write CSV copies alongside Parquet | `true` |
| `export_hypotheses_csv` | Also export `all_hypotheses.csv` (can exceed 100 GB) | follows `export_csv` |
| `persist_hypothesis_source_ids` | Write the hypothesis conflict graph as `.bin` sidecars for post-hoc analysis. Instrumentation only — cannot change any matching result. | `true` |
| `random_seed` | Seed for all sampling; required for byte-identical runs | unseeded |

> **Reproducibility note:** With `random_seed` set, two runs on the same input produce byte-identical output. Determinism is enforced in two places: (1) the global greedy match assignment breaks posterior ties with a collision-resistant signature of each hypothesis's full source-id set (rather than the non-deterministic parallel-worker completion order), and (2) both the parent and worker RNGs are seeded so the photometric q(m)/n(m) sampling is fixed. Without a `random_seed`, the photometric sampling varies run-to-run by ±1-2 matches.

> **Server note:** `n_cpus` can be set to the full core count of the machine. Read-only shared data (photometric distributions, pixel densities, pixel coverage) is written to memory-mapped binary blobs before workers are forked, so the kernel page cache holds a single physical copy no matter how many workers run — rather than one deserialized copy per worker, which at 100+ catalogs would add hundreds of GB. Accumulators write to binary temp files instead of growing Python lists in the parent, and catalogs and spatial groups are cached to disk and reloaded in chunks, keeping peak RAM bounded. On Linux a guard thread watches `/proc/meminfo` and stops gracefully between chunks if available RAM falls below `memory_guard_gb`; workers are protected against orphaning via `PR_SET_PDEATHSIG`.

See `config.yaml` for a complete example with all parameters.

## Scientific Background

LyRA implements a Bayesian cross-matching framework combining:

- **Pineau et al. (2017)**, A&A, 597, A89 - Position likelihood calculation (chi-squared from weighted mean)
- **Budavari & Szalay (2008)**, ApJ, 679, 301 - Bayesian framework, dimensionless posteriors
- **Sutherland & Saunders (1992)**, MNRAS, 259, 413 - Likelihood ratio methodology

The odds are **dimensionless** for any number of catalogs n >= 2:

```
p_pos  = B_pos / (4π)^(n-1)              positional density        [sr^-(n-1)]
prior  = ρ* / ∏ρ_i,  ρ* = f × min(ρ_i)   prior odds                [sr^(n-1)]
odds   = p_pos × B_phot × prior          dimensionless odds ratio
P(H_i) = odds_i / (1 + Σ odds_j)         proper probability in [0,1]
```

This is the Budavári & Szalay (2008) prior P₀ = N*/∏N_i written with densities: the sky area cancels for every n, so neither the HEALPix pixel area nor the search radius enters the odds. Each ρ_i is the local density of catalog i around source i (sources / cell area), where the cell is the HEALPix pixel containing the source (`density_estimator: pixel`) or an adaptive sub-pixel of it (`split`); f is the prior completeness (`prior_completeness`, or a per-catalog-set table). The odds (stored as `B_total`) are the **posterior odds** against the null; the output column `density_prior` holds the natural log of ρ*/∏ρ_i. Match acceptance tests the group-independent `match_probability = odds/(1+odds)`, while the group-normalized `posterior_probability = odds_i/(1+Σ odds_j)` ranks competing hypotheses.

See `THEORY_GUIDE.md` for the full derivation, a worked example in two density regimes, and a discussion of where the framework's independence assumption breaks down.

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

- **`THEORY_GUIDE.md`** - The statistical framework: derivations, worked example, and the method's known limits
- **`config.yaml`** - Annotated configuration with every parameter

## License

MIT License

## Citation

If you use LyRA in your research, please cite the paper that introduces it, and the underlying methodology papers listed under [Scientific Background](#scientific-background).

```bibtex
@article{Peca2026AGNDB,
  author        = {Peca, Alessandro and Cappelluti, Nico and Urry, C. Megan and others},
  title         = {{AGN-DB}: A Unified Multi-Wavelength Database of Active Galactic Nuclei},
  journal       = {arXiv e-prints},
  year          = {2026},
  eprint        = {2609.04322},
  archivePrefix = {arXiv},
  primaryClass  = {astro-ph.GA}
}
```
