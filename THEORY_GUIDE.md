# The Complete Theory of Bayesian Astronomical Catalog Matching

*A comprehensive guide for students new to Bayesian statistics and multi-wavelength astronomy*

---

## Table of Contents

1. [Introduction: The Multi-Wavelength Universe](#introduction)
2. [The Problem: Why Simple Matching Fails](#the-problem)
3. [Bayesian Statistics: A Gentle Introduction](#bayesian-basics)
4. [The Astronomical Matching Problem](#astronomical-matching)
5. [The Mathematical Framework](#mathematical-framework)
6. [Detailed Equation Derivations](#equation-derivations)
7. [Implementation Strategy](#implementation)
8. [Real-World Example](#example)
9. [Advanced Topics](#advanced-topics)

---

## 1. Introduction: The Multi-Wavelength Universe {#introduction}

### Why Multi-Wavelength Astronomy?

Imagine looking at a city at night. With your eyes alone, you see lights from windows and streetlights. But if you had X-ray vision, you'd see the electrical wiring inside buildings. With infrared vision, you'd see heat patterns. Each "wavelength" reveals different aspects of the same objects.

**The same is true for astronomical objects:**

- **X-rays**: Reveal hot gas, black holes, stellar coronae, supernova remnants
- **Optical**: Show stellar photospheres, galaxy structures, nebulae  
- **Infrared**: Detect cool stars, dust, star formation regions
- **Radio**: Map magnetic fields, cold gas, pulsars

### The Challenge

Each telescope survey detects sources in its own wavelength, creating separate catalogs:

```
X-ray Survey:    [Source A at 10h 30m, +40°], [Source B at 15h 45m, +60°], ...
Optical Survey:  [Star 1 at 10h 30m, +40°], [Star 2 at 12h 15m, +25°], ...  
IR Survey:       [Object α at 10h 30m, +40°], [Object β at 8h 20m, +15°], ...
```

**Question**: Which detections are the same physical object seen at different wavelengths?

This is the **source matching problem** - the central challenge of multi-wavelength astronomy.

---

## 2. The Problem: Why Simple Matching Fails {#the-problem}

### Naive Approach: "Closest Neighbor"

**Simple idea**: Match each source to its closest neighbor in other catalogs.

```python
# Pseudo-code for naive matching
for xray_source in xray_catalog:
    closest_optical = find_closest(xray_source, optical_catalog)
    if distance(xray_source, closest_optical) < threshold:
        record_match(xray_source, closest_optical)
```

### Why This Fails

#### Problem 1: Different Angular Resolutions

- **X-ray telescopes**: ~15" resolution (sources appear "fuzzy")  
- **Optical telescopes**: ~1" resolution (sources appear "sharp")
- **Radio telescopes**: 1-10" resolution (variable)

**Result**: Position uncertainties vary dramatically between catalogs.

#### Problem 2: Crowded Fields

In dense star fields, multiple sources lie within the matching radius:

```
X-ray Source A: Position (150.123°, +2.456°) ± 5"

Nearby optical sources within 15":
- Optical Source 1: (150.121°, +2.458°)  [3" away]
- Optical Source 2: (150.125°, +2.454°)  [8" away]  
- Optical Source 3: (150.118°, +2.461°)  [12" away]
```

**Which one is the real counterpart?** Simple distance doesn't tell us.

#### Problem 3: Random Chance Alignments

In a field with 1000 optical sources per square degree, approximately 3-5 sources will lie within 15" of any random position **by pure chance**.

**Fundamental issue**: We need to distinguish **real physical associations** from **random chance alignments**.

#### Problem 4: Multiple Catalog Matching

With N catalogs, the complexity explodes:
- 2 catalogs: N₁ × N₂ potential pairs
- 3 catalogs: Need to consider 2-way AND 3-way matches
- 4+ catalogs: Combinatorial explosion

### The Need for Statistical Rigor

We need a framework that:
1. **Accounts for position uncertainties** in each catalog
2. **Calculates probabilities** rather than binary yes/no decisions
3. **Considers all possible matches** simultaneously  
4. **Uses additional information** (colors, magnitudes) when available
5. **Accounts for source density** (crowding effects)

**Enter: Bayesian Statistics**

---

## 3. Bayesian Statistics: A Gentle Introduction {#bayesian-basics}

### What is Bayesian Statistics?

**Classical (Frequentist) approach**: "What's the probability of seeing this data, given a hypothesis?"

**Bayesian approach**: "What's the probability of a hypothesis being true, given the data I observed?"

This is **exactly** what we want for source matching: *"What's the probability that these sources are physically associated, given their positions and properties?"*

### Bayes' Theorem

The fundamental equation of Bayesian statistics:

```
P(Hypothesis | Data) = P(Data | Hypothesis) × P(Hypothesis) / P(Data)
```

**In English**: 
- **P(Hypothesis | Data)**: Probability hypothesis is true given the data (**POSTERIOR**)
- **P(Data | Hypothesis)**: Probability of observing data if hypothesis is true (**LIKELIHOOD**)
- **P(Hypothesis)**: Prior belief about hypothesis before seeing data (**PRIOR**)
- **P(Data)**: Total probability of observing the data (**EVIDENCE**)

### Astronomical Example

**Hypothesis**: "X-ray source A and optical source B are the same object"  
**Data**: "They are separated by 3 arcseconds"

Using Bayes' theorem:
```
P(Same object | 3" separation) = 
    P(3" separation | Same object) × P(Same object) / P(3" separation)
```

**Breaking it down**:
- **P(3" separation | Same object)**: If they're the same, how likely is 3" separation? (depends on position errors)
- **P(Same object)**: Before seeing positions, how likely are they to be the same? (depends on source density)  
- **P(3" separation)**: What's the total probability of any source being 3" away? (normalization)

### Multiple Competing Hypotheses

In real astronomy, we have multiple possible explanations:

- **H₀**: No matches (all sources are unrelated)
- **H₁**: X-ray A matches Optical B  
- **H₂**: X-ray A matches Optical C
- **H₃**: X-ray A, Optical B, and IR D are all the same object

We calculate P(Hᵢ | Data) for each hypothesis and pick the most probable.

---

## 4. The Astronomical Matching Problem {#astronomical-matching}

### Mathematical Setup

Consider a spatial group of sources from different catalogs within a search radius:

```
Group contains:
- X-ray sources: {X₁, X₂}  
- Optical sources: {O₁, O₂, O₃}
- Infrared sources: {I₁}
```

### Possible Match Hypotheses

We generate **all possible cross-catalog combinations**:

**2-way matches**:
- H₁: X₁ ↔ O₁  
- H₂: X₁ ↔ O₂
- H₃: X₁ ↔ O₃
- H₄: X₁ ↔ I₁
- H₅: X₂ ↔ O₁
- H₆: X₂ ↔ O₂  
- H₇: X₂ ↔ O₃
- H₈: X₂ ↔ I₁
- H₉: O₁ ↔ I₁
- H₁₀: O₂ ↔ I₁  
- H₁₁: O₃ ↔ I₁

**3-way matches**:
- H₁₂: X₁ ↔ O₁ ↔ I₁
- H₁₃: X₁ ↔ O₂ ↔ I₁
- H₁₄: X₁ ↔ O₃ ↔ I₁  
- H₁₅: X₂ ↔ O₁ ↔ I₁
- H₁₆: X₂ ↔ O₂ ↔ I₁
- H₁₇: X₂ ↔ O₃ ↔ I₁

**Plus the null hypothesis**: H₀ (no matches)

### The Bayesian Framework

For each hypothesis Hₖ, we compute dimensionless **odds** and then posterior probabilities:

```
odds_k = B_n_k × B_phot_k / λ_k        (dimensionless)

P(Hₖ | data) = odds_k / (1 + ∑ᵢ odds_i)   (proper probability)
```

Where:
- **B_n**: Dimensionless positional Bayes factor (how well do positions agree?)
- **B_phot**: Photometric Bayes factor (do colors/magnitudes support the match?)
- **λ**: Spurious association rate (how likely is this alignment by chance?)

---

## 5. The Mathematical Framework {#mathematical-framework}

### Three Components of the Posterior

The posterior for each hypothesis is computed from three dimensionless quantities:

```
odds = B_n × B_phot / λ

where:
  B_n = B_pos × [Ω/(4π)]^(n-1)    (dimensionless position Bayes factor)
  λ   = Ω × geo × ∏ρ_i            (dimensionless spurious rate)

P(H_i | data) = odds_i / (1 + Σ_j odds_j)
```

1. **B_n**: Dimensionless positional Bayes factor (how well do positions agree?)
2. **B_phot**: Photometric Bayes factor (do colors/magnitudes make sense?)
3. **λ**: Spurious association rate (how likely is this alignment by chance?)

**Consistency check**: B_pos evaluated in radians is the Budavári & Szalay all-sky Bayes factor (uniform position prior over the sphere); the [Ω/(4π)]^(n-1) factor rescales that prior from the full sky to the HEALPix pixel, consistent with λ being built from per-pixel densities. B_phot is a likelihood ratio, and λ = Ω × geo × ∏ρ is a pure number (sr × sr^(n-1) × sr^(-n)), so the odds are dimensionless for all n.

Let's examine each component:

### 1. Positional Bayes Factor (B_pos)

**Question**: Given the position uncertainties, how likely is the observed spatial configuration if the sources are physically associated?

**Key insight**: If sources are the same object, their positions should be consistent within measurement errors.

#### For a 2-source match:

Consider X-ray source at position (α₁, δ₁) with error σ₁ and optical source at (α₂, δ₂) with error σ₂.

**If they're the same object**, they should have the same true position (α₀, δ₀). The observed positions are:
- (α₁, δ₁) = (α₀, δ₀) + noise₁
- (α₂, δ₂) = (α₀, δ₀) + noise₂

**Two-catalog positional Bayes factor** (the n=2 case of the general formula below):
```
B_pos = 2 × (w₁w₂)/(w₁ + w₂) × exp(-w₁w₂ψ²/2(w₁ + w₂))
      = [2/(σ₁² + σ₂²)] × exp(-ψ²/2(σ₁² + σ₂²))
```

Where:
- w₁ = 1/σ₁² (weight = inverse variance)
- w₂ = 1/σ₂² (weight = inverse variance)  
- ψ = angular separation between sources

**Caution**: this is the standard two-catalog Bayes factor of Budavári & Szalay (2008), **not** a Rayleigh distribution — a Rayleigh PDF carries a leading factor of ψ. The Rayleigh distribution describes the *separation distribution of true matches*, which is a different object.

**If they're different objects**, separations are random according to spatial distribution.

#### For N-source matches:

The full **Budavári & Szalay (2008) formula**:

```
B_pos = 2^(n-1) × (∏wᵢ)/(∑wᵢ) × exp(-∑ᵢ<ⱼ wᵢwⱼψ²ᵢⱼ / 2∑wᵢ)
```

**Breaking it down**:
- **2^(n-1)**: Normalization factor for n sources
- **(∏wᵢ)/(∑wᵢ)**: Weight factor (higher for well-measured sources)
- **exp(...)**: Exponential penalty for large separations

#### Prior Rescaling to the Pixel Scale

With weights w_i = 1/σ_i² computed in **radians**, B_pos is the Budavári & Szalay (2008) **all-sky Bayes factor**: it implicitly assumes a uniform position prior over the full celestial sphere (4π sr). The chi-squared exponent is dimensionless (computed in any consistent unit — arcseconds are fine since they cancel in the ratio).

LyRA builds the spurious rate λ from **per-pixel** source densities, so the position prior must be rescaled from the full sky to the HEALPix pixel:

```
B_n = B_pos × [Ω/(4π)]^(n-1)

where Ω = 4π / (12 × nside²)  is the pixel solid angle in steradians
```

Note that [Ω/(4π)]^(n-1) is itself a pure number — it does not change units. Its role is to rescale the uniform position prior from the full sphere to the pixel, keeping B_n consistent with the per-pixel densities that enter λ.

**Physical interpretation**:
- **Compact groups of well-measured sources** → Large B_pos
- **Spread-out groups or poorly-measured sources** → Small B_pos
- **Exponential dependence** → Small position errors much more important than large ones
- **For n=2**: Ω cancels in the final odds ratio (no pixel-size dependency)
- **For n≥3**: Ω properly accounts for multi-way coincidence geometry

### 2. Photometric Bayes Factor (B_phot)

**Question**: Do the colors and magnitudes support the hypothesis that these are the same object?

#### The Two-Population Model

We model two populations:
- **q(m₁, m₂, ...)**: Magnitude distribution of **real multi-wavelength matches**
- **n(m₁, m₂, ...)**: Magnitude distribution of **random source pairs**

**Bayes factor**:
```
B_phot = q(magnitudes) / n(magnitudes)
```

**For multi-source matches**:
```
B_phot = ∏[q(mᵢ, mⱼ) / n(mᵢ, mⱼ)]  for all catalog pairs (i,j)
```

#### Building the Distributions

**Step 1**: Extract magnitude pairs from spatially-matched sources (small separations):
```python
q_distribution = histogram_of_magnitudes(spatially_close_pairs)
```

**Step 2**: Model random pairs using catalog marginal distributions:
```python
total_distribution = outer_product(catalog1_mags, catalog2_mags)  
n_distribution = total_distribution - q_distribution
```

**Physical interpretation**:
- **B_phot > 1**: Colors consistent with real multi-wavelength objects
- **B_phot < 1**: Colors more consistent with chance alignment
- **B_phot = 1**: No photometric information (missing data or flat prior)

#### Example: X-ray + Optical Colors

Real X-ray/optical matches show specific color patterns:
- **X-ray bright + optically blue**: Active galactic nuclei  
- **X-ray bright + optically red**: Low-mass X-ray binaries
- **X-ray faint + any optical**: Stellar coronae

Random pairs show no correlation between X-ray flux and optical color.

### 3. Spurious Association Rate (λ)

**Question**: How likely is it that n sources from different catalogs would align by pure chance?

#### The Dimensionless Spurious Rate

The spurious rate λ quantifies the expected number of chance n-way alignments within the search volume. It is computed as:

```
λ = Ω × geo × ∏ρᵢ
```

**Where**:
- **Ω = 4π/(12 × nside²)**: HEALPix pixel solid angle (steradians)
- **geo = [π × Σσᵢ² × k²]^(n-1) / (n-1)!**: Geometric search volume factor (sr^(n-1))
- **∏ρᵢ**: Product of local source densities from all n catalogs (sr^(-n))
- **σᵢ**: Position errors in radians
- **k**: Search radius multiplier (default: 3.0σ)

**Unit check**: sr × sr^(n-1) × sr^(-n) = 1 (dimensionless for all n)

#### Physical Interpretation

| Quantity | Meaning |
|----------|---------|
| **geo** | Size of the positional search volume where n sources could align |
| **∏ρᵢ** | Joint probability density of finding one source from each catalog |
| **Ω** | Local survey area (pixel solid angle) |
| **λ << 1** | Chance alignments are rare → matches likely real |
| **λ >> 1** | Field is crowded → spurious matches dominate |

The factorial (n-1)! in the geometric factor accounts for the fact that the ordering of associations doesn't matter.

#### How It Enters the Posterior

The spurious rate appears in the denominator of the odds ratio:

```
odds = B_n × B_phot / λ
```

- **B_n > λ**: Positional evidence outweighs chance alignment → odds > 1 → likely match
- **B_n < λ**: Chance alignment more likely → odds < 1 → likely spurious

#### Example Calculation

For X-ray (σ=1.84"), VHS (σ=0.1"), SPIES (σ=0.5") at nside=512:

```
σ_rad = [8.92e-6, 4.85e-7, 2.42e-6] radians
Σσ² = 8.58e-11 rad²
k = 3.0

geo = [π × 8.58e-11 × 9]^2 / 2! = 2.93e-18 sr²
∏ρ = ρ_X × ρ_VHS × ρ_SPIES  (sources/sr³)
Ω = 4π/(12 × 512²) = 3.99e-6 sr

λ = Ω × geo × ∏ρ  (dimensionless)
```

#### Behavior at Different n

**For n=2**: Ω cancels in the odds ratio B_n/λ — the posterior depends only on positional evidence relative to local density, with no pixel-size dependency.

**For n≥3**: Ω does NOT cancel. The Ω^(n-2) residual properly reflects that multi-way coincidences in smaller sky areas are more significant — a 3-way alignment within a tiny pixel is much less likely to be spurious than in a large pixel.

#### Literature Support

- **Pineau et al. (2017, A&A, 597, A89, Eq. 74)**: Geometric factor derivation
- **Budavári & Szalay (2008, ApJ, 679, 301)**: Bayesian framework with pixel solid angle
- **Sutherland & Saunders (1992, MNRAS, 259, 413)**: Likelihood ratio methodology

#### Relationship to B_pos

The spurious rate λ and positional Bayes factor B_n are **independent but complementary**:

| Component | Uses | Measures |
|-----------|------|----------|
| **B_n** | Separations ψ, errors σ | Do these specific sources agree in position? |
| **λ** | Densities ρ, errors σ, pixel area Ω | How likely is ANY chance alignment here? |

B_n asks "do these positions match?", while λ asks "could this happen by accident?"

---

## 6. Detailed Equation Derivations {#equation-derivations}

### Derivation of Positional Bayes Factor

#### Starting Point: Maximum Likelihood Estimation

If n sources are the same object, they share a common true position (α₀, δ₀). Each observed position follows a 2D Gaussian:

```
P(αᵢ, δᵢ | α₀, δ₀) = (wᵢ/2π) × exp(-wᵢ/2 × [(αᵢ-α₀)² + (δᵢ-δ₀)²])
```

For small angles, (αᵢ-α₀)² + (δᵢ-δ₀)² ≈ ψᵢ₀² (angular separation squared).

#### Maximum Likelihood Position

The best estimate of the true position is the **weighted mean**:

```
α₀ = (∑ wᵢαᵢ)/(∑ wᵢ)
δ₀ = (∑ wᵢδᵢ)/(∑ wᵢ)  
```

#### Likelihood of Observed Configuration

Substituting the ML position back, the full Gaussian likelihood is:

```
P(all positions | same object) = (2π)^(-(n-1)/2) × (∏wᵢ)^(1/2) × (∑wᵢ)^(-(n-1)/2) ×
                                  exp(-1/2 ∑ᵢ<ⱼ wᵢwⱼψ²ᵢⱼ/(∑wᵢ))
```

This is the mathematically rigorous result from marginalizing over the true 2D position.

#### Published Budavári & Szalay (2008) Formula

After normalization against the null hypothesis and simplification, the **published practical formula** is:

```
B_pos = 2^(n-1) × (∏wᵢ)/(∑wᵢ) × exp(-∑ᵢ<ⱼ wᵢwⱼψ²ᵢⱼ / 2∑wᵢ)
```

**Reference**:
- Budavári & Szalay 2008, ApJ, 679, 301 (original paper)
- Pineau et al. 2017, A&A, 597, A89, Eq. 65 (independent verification)

**Differences from full likelihood**:
- Uses **2^(n-1)** instead of (2π)^(-(n-1)/2) (equivalent for hypothesis testing)
- Uses **(∏wᵢ)/(∑wᵢ)** instead of fractional exponents (simplified form)
- This is a χ² test with 2(n-1) degrees of freedom, not strict Bayesian evidence

**Key insights from derivation**:
1. **Weighted mean** is the optimal position estimator
2. **Exponential penalty** comes from Gaussian error model
3. **Weight factors** reflect confidence in each measurement
4. **2^(n-1) factor** accounts for 2 degrees of freedom per catalog pair
5. **Formula is dimensionless**: ψ and σ can be in any units as long as they match

### Derivation of Posterior Probabilities

#### Model Comparison Framework

We have competing hypotheses H₀, H₁, H₂, ... for each spatial group. For each match hypothesis H_k, we compute dimensionless odds:

```
odds_k = B_n_k × B_phot_k / λ_k
```

where B_n is the dimensionless position Bayes factor, B_phot is the photometric Bayes factor, and λ is the spurious association rate. All three are dimensionless, so odds_k is dimensionless.

**The 1/λ factor is the prior odds.** With prior match probability P_prior = 1/(1+λ) (reported as `prior` in the output), the prior odds are P_prior/(1−P_prior) = 1/λ. So odds_k = (Bayes factor) × (prior odds): odds_k is the **posterior odds** of H_k against the null hypothesis — not a pure Bayes factor. In the code and output it is stored as `B_total`. Evidence multiplies (only the logs add); B_total is never a sum of components.

#### Final Posterior Formula

```
P(H₀ | Data) = 1 / (1 + ∑ᵢ odds_i)           # Null hypothesis (no matches)
P(Hₖ | Data) = odds_k / (1 + ∑ᵢ odds_i)      # Match hypothesis k
```

**Verification**: P(H₀) + ∑ P(Hₖ) = (1 + ∑ odds_i) / (1 + ∑ odds_i) = 1 ✓

**Key property**: Since all odds are dimensionless, the posteriors are proper probabilities between 0 and 1 for any number of catalogs n ≥ 2.

**Two related output quantities** (do not confuse them):
- `match_probability` = odds_k / (1 + odds_k) — probability of H_k versus the **null alone**; group-independent. This is what the post-hoc acceptance filter tests.
- `posterior_probability` = odds_k / (1 + ∑ᵢ odds_i) — **group-normalized** posterior over all competing hypotheses in the spatial group. This is what ranks hypotheses in the global greedy assignment.

#### Numerical Implementation

In practice, odds can span many orders of magnitude. The log-sum-exp trick provides numerical stability:

```
log_evidence = log(1 + ∑ exp(log_odds_i))

# Stable computation:
max_log = max(log_odds_i)
log_evidence = max_log + log(exp(-max_log) + ∑ exp(log_odds_i - max_log))

log P(Hₖ) = log_odds_k - log_evidence
```

---

## 7. Implementation Strategy {#implementation}

### Spatial Organization

#### Step 1: HEALPix Pixelization  
Divide the sky into equal-area pixels for efficient processing:

```python
import healpy as hp
pixels = hp.ang2pix(nside=512, theta=dec, phi=ra)
```

Benefits:
- **Parallel processing**: Each pixel independent
- **Local density calculation**: Accurate priors  
- **Memory efficiency**: Process one pixel at a time

#### Step 2: Boundary Buffer Zones

Sources near pixel edges need special handling:

```python
def get_pixel_with_buffer(pixel_id, sources, healpix_surface, search_radius):
    extended_sources = list(pixel_sources)
    neighbors = hp.get_all_neighbours(nside, pixel_id)
    
    for neighbor_pixel in neighbors:
        for neighbor_source in healpix_surface[neighbor_pixel]:
            for current_source in pixel_sources:
                if angular_separation(current_source, neighbor_source) <= search_radius:
                    extended_sources.append(neighbor_source)
                    break
    return extended_sources
```

#### Step 3: Spatial Grouping

Within each pixel, form groups of sources within search radius:

```python
from sklearn.neighbors import BallTree

def form_spatial_groups(sources, search_radius):
    coords = np.radians([[s['ra'], s['dec']] for s in sources])
    tree = BallTree(coords, metric='haversine')

    # Find cross-catalog neighbors only
    adjacency = build_cross_catalog_adjacency(tree, sources, search_radius)
    groups = connected_components(adjacency)

    return groups
```

#### Step 4: Component Splitting for Oversized Groups

When connected components exceed a maximum extent (e.g., 112.5"), they are split using **agglomerative clustering** with error-weighted distances:

**Error-Weighted Distance**:
```
d_eff(i,j) = θ_ij / √(σ_i² + σ_j²)
```

Where:
- θ_ij = angular separation between sources i and j
- σ_i, σ_j = position errors of the sources

This ensures sources with compatible position errors stay together regardless of their catalog origin.

```python
from scipy.cluster.hierarchy import linkage, fcluster

def split_component_by_clustering(sources, max_extent):
    # Compute error-weighted pairwise distances
    distances = compute_error_weighted_distances(sources)

    # Agglomerative clustering with complete linkage
    Z = linkage(distances, method='complete')

    # Cut tree at threshold (in sigma units)
    labels = fcluster(Z, t=sigma_threshold, criterion='distance')

    return group_by_labels(sources, labels)
```

**Key properties**:
- **Symmetric**: No primary catalog - all sources treated equally
- **Error-aware**: High-precision sources cluster tightly, low-precision sources can span larger distances
- **Spatially coherent**: Nearby sources stay together (unlike graph-traversal methods)

### Hypothesis Generation

For each spatial group, generate all possible match combinations:

```python
from itertools import combinations, product

def generate_all_hypotheses(spatial_group):
    # Group sources by catalog
    catalog_sources = defaultdict(list)
    for source in spatial_group:
        catalog_sources[source['catalog_id']].append(source)
    
    hypotheses = []
    catalog_ids = list(catalog_sources.keys())
    
    # Generate k-way matches for k = 2, 3, ..., n_catalogs
    for k in range(2, len(catalog_ids) + 1):
        for catalog_combination in combinations(catalog_ids, k):
            source_lists = [catalog_sources[cat] for cat in catalog_combination]
            
            # All possible source selections from chosen catalogs
            for source_tuple in product(*source_lists):
                hypothesis = {
                    'sources': list(source_tuple),
                    'catalogs': list(catalog_combination),
                    'type': f'{k}-way_match'
                }
                hypotheses.append(hypothesis)
    
    return hypotheses
```

### Odds Calculation

#### Efficient Vectorized Implementation

```python
def calculate_odds(hypotheses, config, photometric_distributions, pixel_densities):
    nside = config['healpix_nside']
    omega = 4 * np.pi / (12 * nside**2)  # Pixel solid angle (sr)
    results = []

    for hypothesis in hypotheses:
        sources = hypothesis['sources']
        n = len(sources)

        if n < 2:
            continue

        # 1. Positional Bayes Factor (radians → all-sky Bayes factor)
        sigmas_rad = np.array([np.radians(s['pos_error'] / 3600.0) for s in sources])
        weights = 1.0 / sigmas_rad**2  # rad^-2

        # Chi-squared (dimensionless — can use arcseconds)
        chi_squared = compute_chi_squared(sources)

        # B_pos in sr^-(n-1)
        log_B_pos = (n-1) * np.log(2)
        log_B_pos += 0.5 * (np.log(1/np.sum(weights)**2) - np.log(np.prod(sigmas_rad**4)))
        log_B_pos -= 0.5 * chi_squared

        # B_n = B_pos × [Ω/(4π)]^(n-1) → prior rescaled to the pixel
        log_B_n = log_B_pos + (n-1) * np.log(omega / (4 * np.pi))

        # Early termination
        if np.exp(log_B_pos) < config['min_bayes_factor_threshold']:
            continue

        # 2. Photometric Bayes Factor (dimensionless)
        B_phot = calculate_photometric_bayes_factor(sources, photometric_distributions)

        # 3. Spurious Rate λ = Ω × geo × ∏ρ (dimensionless)
        sigma_rad_list = [np.radians(s['pos_error'] / 3600.0) for s in sources]
        sum_sigma_sq = sum(s**2 for s in sigma_rad_list)
        k = config['search_radius_multiplier']
        geo = (np.pi * sum_sigma_sq * k**2)**(n-1) / factorial(n-1)

        pixel_id = sources[0]['pixel']
        densities = [pixel_densities[pixel_id][s['catalog_id']] for s in sources]
        rho_product = np.prod(densities)

        lambda_spur = omega * geo * rho_product

        # 4. Dimensionless odds = B_n × B_phot / λ
        log_odds = log_B_n + np.log(max(B_phot, 1e-300)) - np.log(max(lambda_spur, 1e-300))
        odds = np.exp(np.clip(log_odds, -700, 700))

        results.append({
            **hypothesis,
            'B_pos': np.exp(log_B_pos),
            'B_phot': B_phot,
            'lambda_spur': lambda_spur,
            'odds': odds  # Stored as B_total for posterior computation
        })

    return results
```

### Global Assignment Problem

Resolve conflicts where multiple hypotheses claim the same source:

```python
def solve_global_assignment(all_hypotheses):
    # Calculate posterior probabilities within each group
    # B_total stores dimensionless odds for each hypothesis
    groups = group_hypotheses_by_spatial_group(all_hypotheses)

    for group_hypotheses in groups:
        total_odds = sum(h['B_total'] for h in group_hypotheses)
        for h in group_hypotheses:
            h['posterior_probability'] = h['B_total'] / (1 + total_odds)
    
    # Sort globally by posterior probability
    all_hypotheses.sort(key=lambda h: h['posterior_probability'], reverse=True)
    
    # Greedy selection ensuring no source appears twice
    selected = []
    used_sources = set()
    
    for hypothesis in all_hypotheses:
        source_ids = {(s['catalog_id'], s['source_id']) for s in hypothesis['sources']}
        
        if not (source_ids & used_sources):  # No conflicts
            hypothesis['globally_selected'] = True
            selected.append(hypothesis)
            used_sources.update(source_ids)
        else:
            hypothesis['globally_selected'] = False
    
    return selected
```

---

## 8. Real-World Example {#example}

### Sample Data

Consider a spatial group containing:

```
X-ray Source:    RA=150.123°, Dec=+2.456°, Error=2.0", Flux=1.2e-14 erg/cm²/s
Optical Source:  RA=150.125°, Dec=+2.459°, Error=0.5", r_mag=19.3
IR Source:       RA=150.121°, Dec=+2.454°, Error=1.0", K_mag=17.8
```

### Step-by-Step Calculation

#### 1. Generate Hypotheses

```
H₁: X-ray ↔ Optical        (2-way match)
H₂: X-ray ↔ IR            (2-way match)
H₃: Optical ↔ IR          (2-way match)  
H₄: X-ray ↔ Optical ↔ IR  (3-way match)
```

#### 2. Calculate Separations

```
X-ray to Optical: 3.7"
X-ray to IR:      2.8"  
Optical to IR:    4.2"
```

#### 3. Calculate B_pos for Each Hypothesis

**H₁ (X-ray ↔ Optical)**:
```
w₁ = 1/(2.0")² = 0.25 arcsec⁻²
w₂ = 1/(0.5")² = 4.0 arcsec⁻²
ψ₁₂ = 3.7" = 3.7/206265 = 1.79×10⁻⁵ radians

B_pos = 2¹ × (0.25×4.0)/(0.25+4.0) × exp(-0.25×4.0×(1.79×10⁻⁵)²/2(0.25+4.0))
      = 2 × 1.0/4.25 × exp(-3.07×10⁻¹¹)  
      = 2 × 0.235 × 1.0
      = 0.47
```

**H₂ (X-ray ↔ IR)**:
```
w₁ = 1/(2.0")² = 0.25 arcsec⁻²  
w₃ = 1/(1.0")² = 1.0 arcsec⁻²
ψ₁₃ = 2.8" = 1.36×10⁻⁵ radians

B_pos = 2¹ × (0.25×1.0)/(0.25+1.0) × exp(-0.25×1.0×(1.36×10⁻⁵)²/2(0.25+1.0))
      = 2 × 0.25/1.25 × exp(-1.85×10⁻¹¹)
      = 2 × 0.2 × 1.0  
      = 0.40
```

**H₃ (Optical ↔ IR)**:
```
w₂ = 4.0 arcsec⁻²
w₃ = 1.0 arcsec⁻²  
ψ₂₃ = 4.2" = 2.04×10⁻⁵ radians

B_pos = 2¹ × (4.0×1.0)/(4.0+1.0) × exp(-4.0×1.0×(2.04×10⁻⁵)²/2(4.0+1.0))
      = 2 × 4.0/5.0 × exp(-3.33×10⁻¹¹)
      = 2 × 0.8 × 1.0
      = 1.60
```

**H₄ (X-ray ↔ Optical ↔ IR)** - 3-way match:
```
n = 3, so normalization = 2²  = 4

Weights: w₁=0.25, w₂=4.0, w₃=1.0
Weight factor: (0.25×4.0×1.0)/(0.25+4.0+1.0) = 1.0/5.25 = 0.19

Pairwise separations:
ψ₁₂ = 3.7", ψ₁₃ = 2.8", ψ₂₃ = 4.2"

Exponential term:
= exp(-(0.25×4.0×(3.7")² + 0.25×1.0×(2.8")² + 4.0×1.0×(4.2")²)/(2×5.25))
= exp(-(13.69 + 1.96 + 70.56)/(10.5))
= exp(-8.21)  
= 2.7×10⁻⁴

B_pos = 4 × 0.19 × 2.7×10⁻⁴ = 2.1×10⁻⁴
```

#### 4. Compute Dimensionless B_n and Spurious Rate λ

Using nside=512: Ω = 4π/(12×512²) = 3.99×10⁻⁶ sr

For each hypothesis, B_n = B_pos × [Ω/(4π)]^(n-1):
```
H₁ (2-way): B_n = 0.47 × (3.18×10⁻⁷)¹ = 1.49×10⁻⁷
H₂ (2-way): B_n = 0.40 × (3.18×10⁻⁷)¹ = 1.27×10⁻⁷
H₃ (2-way): B_n = 1.60 × (3.18×10⁻⁷)¹ = 5.09×10⁻⁷
H₄ (3-way): B_n = 2.1×10⁻⁴ × (3.18×10⁻⁷)² = 2.1×10⁻¹⁷
```

Spurious rates λ = Ω × geo × ∏ρ (depend on local density and positional errors):
```
Assume typical values:
H₁: λ = 1.2×10⁻⁸     (X-ray × Optical densities)
H₂: λ = 8.0×10⁻⁹     (X-ray × IR densities)
H₃: λ = 5.0×10⁻⁸     (Optical × IR densities)
H₄: λ = 3.0×10⁻¹⁸    (X-ray × Optical × IR densities)
```

#### 5. Add Photometric Evidence and Compute Odds

Assume B_phot values: 2.5 (X-ray/Opt), 1.8 (X-ray/IR), 3.2 (Opt/IR)

```
odds = B_n × B_phot / λ

H₁: odds = 1.49×10⁻⁷ × 2.5 / 1.2×10⁻⁸ = 31.0
H₂: odds = 1.27×10⁻⁷ × 1.8 / 8.0×10⁻⁹ = 28.6
H₃: odds = 5.09×10⁻⁷ × 3.2 / 5.0×10⁻⁸ = 32.6
H₄: odds = 2.1×10⁻¹⁷ × (2.5×1.8×3.2) / 3.0×10⁻¹⁸ = 101
```

All odds are dimensionless ✓

#### 6. Calculate Posterior Probabilities

```
Sum of odds = 31.0 + 28.6 + 32.6 + 101 = 193.2

P(H₀|data) = 1/(1 + 193.2) = 0.005  (0.5% chance no matches)
P(H₁|data) = 31.0/(1 + 193.2) = 0.160  (16% chance X-ray↔Optical)
P(H₂|data) = 28.6/(1 + 193.2) = 0.147  (15% chance X-ray↔IR)
P(H₃|data) = 32.6/(1 + 193.2) = 0.168  (17% chance Optical↔IR)
P(H₄|data) = 101/(1 + 193.2) = 0.520  (52% chance 3-way match)
```

Verification: 0.005 + 0.160 + 0.147 + 0.168 + 0.520 = 1.0 ✓

#### 7. Interpretation

**Result**: The most likely scenario is the **3-way match** (52%), followed by the individual 2-way pairings (15-17% each).

**Why?**:
- **3-way match has highest odds**: Although B_n is smallest, λ is also much smaller (three-way chance alignments are very rare), making the ratio favorable
- **2-way matches compete**: Each has comparable odds, reflecting genuine positional proximity
- **Null hypothesis is very unlikely** (0.5%): With three sources this close, at least some match is almost certain

**Scientific conclusion**: This group most likely contains a single astrophysical source detected in X-ray, optical, and infrared. The posteriors are proper probabilities that sum to 1.

---

## 9. Advanced Topics {#advanced-topics}

### Computational Optimizations

#### Early Termination

Many hypotheses have extremely low Bayes factors. Implement thresholds:

```python
if B_pos < min_threshold:
    return {'B_total': 0.0}  # Skip — B_pos too small for meaningful odds

# Compute dimensionless B_n and spurious rate
B_n = B_pos * (omega / (4 * np.pi))**(n-1)
lambda_spur = calculate_spurious_rate(sources, pixel_id, config, ...)
odds_pos = B_n / lambda_spur

if odds_pos / (odds_pos + 1.0) < posterior_threshold * 0.1:
    return {'B_total': odds_pos}  # Even strong photometry won't help

# Only compute expensive B_phot for promising hypotheses
B_phot = calculate_photometric_bayes_factor(sources, distributions)
odds = B_n * B_phot / lambda_spur
```

#### Vectorized Distance Calculations

For large hypothesis batches:

```python
def calculate_separation_matrix_vectorized(coordinates):
    """Calculate all pairwise separations simultaneously."""
    n = len(coordinates)
    coords_rad = np.radians(coordinates)
    
    # Broadcasting to compute all pairs at once  
    lat1, lon1 = coords_rad[:, np.newaxis, :]  # Shape (n, 1, 2)
    lat2, lon2 = coords_rad[np.newaxis, :, :]  # Shape (1, n, 2)
    
    # Vectorized haversine formula
    dlat, dlon = lat2 - lat1, lon2 - lon1  
    a = np.sin(dlat/2)**2 + np.cos(lat1) * np.cos(lat2) * np.sin(dlon/2)**2
    c = 2 * np.arcsin(np.sqrt(a))
    
    return c * 180/np.pi * 3600  # Convert to arcseconds
```

#### Parallel Processing

Process HEALPix pixels independently:

```python  
from concurrent.futures import ProcessPoolExecutor
from functools import partial

def parallel_pixel_processing(healpix_surface, config):
    process_pixel = partial(process_single_pixel, config=config)
    pixel_tasks = [(pixel_id, sources) for pixel_id, sources in healpix_surface.items()]
    
    with ProcessPoolExecutor(max_workers=config['n_cpus']) as executor:
        results = list(executor.map(process_pixel, pixel_tasks))

    return combine_results(results)
```

#### Hierarchical Matching for 100+ Catalogs (NEW: 2026-01-12)

When matching many catalogs simultaneously, naive hypothesis generation becomes intractable:

**The Combinatorial Explosion Problem**:
```
For N catalogs, k neighbors each:
- 2 catalogs: k combinations per anchor
- 3 catalogs: k² combinations per anchor
- N catalogs: k^(N-1) combinations per anchor

Example with k=6 neighbors:
- 3 catalogs:  6^2 = 36 combinations (fast)
- 10 catalogs: 6^9 = 10 million combinations (impossible)
- 100 catalogs: 6^99 = astronomical (completely impossible)
```

**Solution: Hierarchical Hypothesis Building**

Instead of generating all k^(N-1) combinations, build hypotheses incrementally:

```python
def generate_hypotheses_hierarchical(anchor_source, catalog_trees, config):
    """
    Hierarchical matching: O(N × k) instead of O(k^N)

    Algorithm:
    1. Start with anchor source
    2. Query ALL other catalogs, get best match from each
    3. Rank catalogs by B_pos (positional Bayes factor)
    4. Add catalogs one by one, only if they improve B_pos
    """
    max_n_way = config.get('max_n_way_match', 10)
    min_improvement = config.get('min_B_pos_improvement', 1.1)

    # Step 1: Query all catalogs, get best match from each
    catalog_best_matches = []
    for cat_id, tree in catalog_trees.items():
        if cat_id == anchor_source['catalog_id']:
            continue

        # K-NN query to find candidates
        distances, indices = tree.query(anchor_coords, k=k_hypothesis)

        # Find best match (highest B_pos)
        best_match = None
        best_B_pos = 0
        for idx, dist in zip(indices, distances):
            candidate = catalog_sources[cat_id][idx]
            B_pos = estimate_B_pos_pairwise(anchor_source, candidate, dist)
            if B_pos > best_B_pos:
                best_B_pos = B_pos
                best_match = candidate

        if best_match:
            catalog_best_matches.append((cat_id, best_B_pos, best_match))

    # Step 2: Rank catalogs by B_pos (best first)
    catalog_best_matches.sort(key=lambda x: x[1], reverse=True)

    # Step 3: Build hypothesis hierarchically
    current_hypothesis = [anchor_source]
    current_B_pos = 1.0

    for cat_id, match_B_pos, best_source in catalog_best_matches:
        if len(current_hypothesis) >= max_n_way:
            break

        # Try adding this source
        trial_hypothesis = current_hypothesis + [best_source]
        trial_B_pos = estimate_B_pos_for_hypothesis(trial_hypothesis)

        # Only add if B_pos improves sufficiently
        if trial_B_pos >= current_B_pos * min_improvement:
            current_hypothesis = trial_hypothesis
            current_B_pos = trial_B_pos

    return current_hypothesis
```

**Why This Works**:

1. **Information Ranking**: Catalogs are ranked by how much positional information they contribute
2. **Greedy but Optimal**: Best matches added first, diminishing returns after
3. **Early Termination**: Stop when adding catalogs doesn't improve B_pos
4. **Linear Complexity**: O(N × k) evaluations instead of O(k^N)

**Mathematical Justification**:

The hierarchical approach is justified by the **submodular** property of positional information:

```
I(S ∪ {c}) - I(S) ≤ I(T ∪ {c}) - I(T)  when T ⊆ S
```

Adding a catalog to a larger hypothesis provides diminishing information gain. Therefore:
- Early catalogs (high B_pos) contribute most information
- Later catalogs contribute less (often negligible)
- Greedy selection is near-optimal

**Performance Comparison**:

| Catalogs | Naive O(k^N) | Hierarchical O(N×k) | Speedup |
|----------|--------------|---------------------|---------|
| 3 | 36 | 18 | 2× |
| 10 | 10 million | 60 | 170,000× |
| 30 | 2 trillion | 180 | 10^10× |
| 100 | Impossible | 600 | ∞ |

**Configuration Parameters**:

```yaml
# Activation threshold (use hierarchical when n_catalogs > this)
smart_catalog_selection_threshold: 6

# Maximum catalogs per hypothesis
max_n_way_match: 10

# Adaptive k based on anchor precision
knn_k_hypothesis_min: 4    # For precise sources (σ ≤ 2")
knn_k_hypothesis_max: 6    # For imprecise sources (σ > 2")

# Minimum B_pos improvement to add catalog (1.1 = 10% improvement)
min_B_pos_improvement: 1.1
```

### Handling Missing Data

#### Photometric Data

When magnitude measurements are missing:

```python
def calculate_photometric_bayes_factor_robust(sources, distributions):
    B_phot = 1.0  # Default to no photometric information
    
    for i in range(len(sources)):
        for j in range(i+1, len(sources)):
            # Check if both sources have magnitude measurements
            if (sources[i].get('magnitude') is not None and 
                sources[j].get('magnitude') is not None):
                
                # Use photometric information
                q_prob, n_prob = lookup_distributions(...)
                B_phot *= q_prob / n_prob
            # else: no photometric constraint (B_phot factor = 1.0)
    
    return B_phot
```

#### Position Errors

Position errors drive the inverse-variance weights `w = 1/σ²`, so an invalid error
value is dangerous: a `0` (commonly used in input catalogs to mean "error not
measured") would be read as a *perfect* position and dominate a weighted-mean merge,
pulling the combined position toward the worst-measured source. LyRA therefore
sanitizes position errors **once at ingestion** (in `load_catalogs`), so every
downstream consumer (B_pos, the weighted-mean output position, the released
`pos_error`) sees the same clean value:

```python
# In load_catalogs(), right after pos_error is populated:
df['pos_error'] = pd.to_numeric(df['pos_error'], errors='coerce')
bad = ~np.isfinite(df['pos_error']) | (df['pos_error'] <= 0)   # NaN / inf / <= 0
if bad.any():
    valid = df.loc[~bad, 'pos_error']
    if len(valid) > 0:
        fallback = float(valid.median())              # catalog's own median error
    else:
        fallback = float(config['angular_resolutions'][catalog_id])  # last resort
    df.loc[bad, 'pos_error'] = fallback
```

The fallback is the **median of that catalog's own valid errors** — self-calibrating
and on the right scale by construction. Only if the entire column is invalid does it
fall back to the catalog's angular resolution. The number of replaced values is logged
so upstream data problems surface rather than being silently absorbed.

### Advanced Priors

#### Magnitude-Dependent Position Errors

Bright sources are often better measured:

```python
def magnitude_dependent_error(magnitude, base_error):
    """Position error decreases with brightness (higher S/N)."""
    if magnitude is None:
        return base_error
    
    # Empirical relation: error ∝ 10^(0.2×magnitude)  
    brightness_factor = 10**(0.2 * (magnitude - 20.0))
    return base_error * max(0.5, brightness_factor)  # Don't go below 50% of base
```

#### Color-Dependent Photometric Priors

Different populations have different color distributions:

```python
def population_aware_photometric_prior(colors, source_type_probabilities):
    """Weight photometric Bayes factor by population probabilities."""
    B_phot_population = 0.0
    
    for population in ['AGN', 'stars', 'galaxies']:
        B_phot_pop = calculate_B_phot_for_population(colors, population)
        population_weight = source_type_probabilities[population]
        B_phot_population += B_phot_pop * population_weight
        
    return B_phot_population
```

### Quality Assessment

#### Cross-Validation

Test matching accuracy using synthetic data:

```python
def validate_matching_accuracy(n_trials=1000):
    results = []
    
    for trial in range(n_trials):
        # Generate synthetic multi-wavelength catalog
        true_sources = generate_random_sources(n_sources=1000)
        observed_catalogs = add_observational_noise(true_sources)
        
        # Run matching
        matches = run_lyra_pipeline(observed_catalogs)
        
        # Evaluate accuracy
        completeness = fraction_recovered(matches, true_sources)
        reliability = fraction_correct(matches, true_sources)
        
        results.append({'completeness': completeness, 'reliability': reliability})
    
    return analyze_validation_results(results)
```

#### Posterior Probability Calibration

Check if stated probabilities match actual match rates:

```python
def check_probability_calibration(matches, validation_set):
    """Verify that P=0.8 matches are actually correct 80% of the time."""
    
    probability_bins = np.arange(0.1, 1.0, 0.1)
    calibration_results = []
    
    for p_low, p_high in zip(probability_bins[:-1], probability_bins[1:]):
        # Find matches in this probability range
        bin_matches = [m for m in matches 
                      if p_low <= m['posterior_probability'] < p_high]
        
        # Check actual success rate
        if len(bin_matches) > 0:
            actual_rate = count_correct_matches(bin_matches, validation_set) / len(bin_matches)
            expected_rate = (p_low + p_high) / 2
            
            calibration_results.append({
                'expected': expected_rate,
                'actual': actual_rate,
                'n_matches': len(bin_matches)
            })
    
    return calibration_results
```

---

## Summary

This guide has covered the complete theoretical foundation of Bayesian astronomical catalog matching:

### Key Concepts Learned

1. **The Problem**: Multi-wavelength astronomy requires matching sources across catalogs with different resolutions, sensitivities, and crowding levels.

2. **Bayesian Framework**: Use probabilities rather than binary decisions, accounting for all uncertainties and prior knowledge.

3. **Three-Component Model**: 
   - **Positional evidence** (how well do positions agree?)
   - **Photometric evidence** (do colors make astrophysical sense?)
   - **Prior knowledge** (how crowded is this region?)

4. **Comprehensive Hypothesis Testing**: Consider all possible match combinations, not just nearest neighbors.

5. **Global Optimization**: Resolve conflicts to ensure each source appears in at most one match.

### Mathematical Framework

- **Positional Bayes Factor**: B_pos = 2^(n-1) × √[det(Σ)/∏det(Vᵢ)] × exp(-χ²/2) — all-sky Bayes factor (radians)
- **Pixel-rescaled B_n**: B_n = B_pos × [Ω/(4π)]^(n-1) — uniform position prior rescaled from the full sky to the HEALPix pixel
- **Photometric Bayes Factor**: B_phot = ∏[q(mᵢ,mⱼ)/n(mᵢ,mⱼ)] — dimensionless
- **Spurious Rate**: λ = Ω × geo × ∏ρᵢ — dimensionless
  - geo = [π × Σσ² × k²]^(n-1) / (n-1)! — geometric search volume in sr^(n-1)
  - Ω = 4π/(12 × nside²) — HEALPix pixel solid angle
  - References: Budavári & Szalay (2008), Pineau et al. (2017)
- **Dimensionless Odds**: odds = B_n × B_phot / λ
- **Posterior Probability**: P(Hₖ|data) = oddsₖ/(1 + ∑oddsᵢ) — proper probability in [0,1]

### Implementation Strategy

- **HEALPix spatial organization** for scalability
- **Boundary buffer zones** to handle pixel edges
- **Adaptive hypothesis sampling**: Two-strategy approach for 100-1000× speedup
  - Exhaustive enumeration for small groups (≤20 sources)
  - Symmetric K-NN sampling with dynamic thresholds for large groups
- **Vectorized calculations** for performance
- **Early termination** to skip unlikely hypotheses
- **Parallel processing** across sky regions

### Quality Tier Classification

LyRA provides a quality tier system to help users filter matches by reliability:

| Tier | Criteria | Interpretation |
|------|----------|----------------|
| **SECURE** | posterior ≥ 0.9 OR (posterior ≥ 0.5 AND n_way ≥ 3) | High-confidence matches |
| **RELIABLE** | posterior ≥ 0.5 OR (posterior ≥ 0.1 AND n_way ≥ 3) | Good matches with strong evidence |
| **POSSIBLE** | posterior ≥ 0.1 AND n_way = 2 | 2-way matches at threshold |
| **UNSURE** | Unmatched source with rejected hypotheses | Had potential matches below threshold |

**Why n-way matters**: 3+ catalog matches are inherently more reliable because the probability of chance alignment across 3+ independent catalogs is much lower than for 2 catalogs. This is why 3-way matches can be considered RELIABLE even at lower posteriors.

**UNSURE tier**: Flags unmatched sources that were part of hypotheses that didn't meet the threshold. Users can investigate these in `all_hypotheses.csv` to understand why they weren't matched.

### Scientific Impact

This framework enables:
- **Rigorous multi-wavelength science** with quantified uncertainties
- **Scalable processing** of billion-source surveys
- **Objective comparison** of different matching strategies
- **Complete statistical analysis** of match probabilities

The LyRA v2.1 implementation represents a state-of-the-art realization of these theoretical principles, providing the astronomical community with a powerful tool for multi-wavelength source matching in the era of large surveys.