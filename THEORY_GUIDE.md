# The Theory of Bayesian Astronomical Catalog Matching

*A guide to the statistical framework behind LyRA, for readers new to Bayesian
inference or to multi-wavelength astronomy.*

This document explains **why** the method works. It contains no source code; for
usage and parameters see `README.md` and `config.yaml`.

---

## Table of Contents

1. [Introduction: The Multi-Wavelength Universe](#1-introduction-the-multi-wavelength-universe)
2. [Why Simple Matching Fails](#2-why-simple-matching-fails)
3. [Bayesian Statistics: A Gentle Introduction](#3-bayesian-statistics-a-gentle-introduction)
4. [The Matching Problem](#4-the-matching-problem)
5. [The Mathematical Framework](#5-the-mathematical-framework)
6. [Derivations](#6-derivations)
7. [From Theory to Practice](#7-from-theory-to-practice)
8. [A Worked Example](#8-a-worked-example)
9. [Interpreting the Output](#9-interpreting-the-output)
10. [Summary](#10-summary)

---

## 1. Introduction: The Multi-Wavelength Universe

Each wavelength reveals a different aspect of the same physical object:

- **X-rays**: hot gas, accreting black holes, stellar coronae, supernova remnants
- **Optical**: stellar photospheres, galaxy structure, nebulae
- **Infrared**: cool stars, dust, star-forming regions
- **Radio**: magnetic fields, cold gas, pulsars

Every survey produces its own catalog, in its own band, with its own astrometric
precision. The central question of multi-wavelength astronomy is therefore:

> **Which detections, in which catalogs, are the same physical object?**

This is the **source matching problem**, and it is the problem LyRA solves.

---

## 2. Why Simple Matching Fails

The naive approach is to link each source to its nearest neighbour in another
catalog whenever the separation is below some fixed radius. This breaks down for
four reasons.

**Different angular resolutions.** X-ray telescopes localize sources to ~15″,
optical telescopes to ~1″. A single global matching radius is simultaneously too
tight for one catalog and far too loose for another. Position uncertainty is a
property of each *measurement*, not of the survey pair.

**Crowded fields.** Within 15″ of an X-ray position there may be three optical
sources at 3″, 8″ and 12″. The nearest is not necessarily the counterpart —
distance alone cannot rank them once measurement errors differ.

**Chance alignments.** In a field with 1000 optical sources per square degree,
several sources fall within 15″ of *any* random position purely by accident. A
match that looks convincing in isolation may be statistically unremarkable given
how crowded the sky is at that position.

**Multiple catalogs.** With N catalogs, one must consider not only pairs, but
every 3-way, 4-way, … association. The number of candidate configurations grows
combinatorially, and picking pairs greedily one catalog at a time gives results
that depend on the order in which catalogs are processed.

What is needed is a framework that weights sources by their individual
precision, returns probabilities rather than yes/no verdicts, evaluates all
plausible configurations simultaneously, uses photometric information when it is
available, and explicitly accounts for local source density.

That framework is Bayesian inference.

---

## 3. Bayesian Statistics: A Gentle Introduction

A frequentist asks: *how probable is this data, given a hypothesis?* A Bayesian
asks the question we actually care about: *how probable is this hypothesis,
given the data I observed?*

**Bayes' theorem**:

```
P(Hypothesis | Data) = P(Data | Hypothesis) × P(Hypothesis) / P(Data)
```

- **P(Hypothesis | Data)** — the **posterior**: what we want to know
- **P(Data | Hypothesis)** — the **likelihood**: how well the hypothesis explains what we saw
- **P(Hypothesis)** — the **prior**: what we believed beforehand
- **P(Data)** — the **evidence**: a normalizing constant

### The astronomical version

Take the hypothesis *"X-ray source A and optical source B are the same object"*
and the data *"they are separated by 3 arcseconds"*:

```
P(same object | 3″ separation) ∝ P(3″ separation | same object) × P(same object)
```

- The **likelihood** is set by the position uncertainties: if the two really are
  one object, a 3″ offset is likely when errors are ~2″ and very unlikely when
  they are ~0.1″.
- The **prior** is set by source density: in a crowded field, any given pair is
  *a priori* less likely to be physically associated, because there are so many
  ways to be close by accident.

Both ingredients are essential. Separation alone answers neither question.

### Competing hypotheses

Real fields admit several mutually exclusive explanations at once:

- **H₀**: nothing is associated — all sources are distinct objects
- **H₁**: X-ray A ↔ Optical B
- **H₂**: X-ray A ↔ Optical C
- **H₃**: X-ray A ↔ Optical B ↔ Infrared D

The framework evaluates every one of them and returns a probability for each,
including for the null hypothesis H₀.

---

## 4. The Matching Problem

### Setup

Sources from different catalogs that lie close enough to be plausibly related
are collected into a **spatial group**, for example:

```
X-ray sources:    {X₁, X₂}
Optical sources:  {O₁, O₂, O₃}
Infrared sources: {I₁}
```

### Enumerating hypotheses

A hypothesis is a set of sources, **at most one per catalog**, asserted to be a
single physical object. For the group above this gives eleven 2-way hypotheses
(X₁↔O₁, X₁↔O₂, …, O₃↔I₁), six 3-way hypotheses (X₁↔O₁↔I₁, …), and the null
hypothesis H₀ in which nothing is associated.

Two points matter here and recur throughout:

- **Subsets are hypotheses too.** X₁↔O₁ and X₁↔O₁↔I₁ are different, competing
  physical claims. Both are evaluated; the data decide.
- **Hypotheses may conflict or coexist.** Two hypotheses that share a source are
  mutually exclusive — a source belongs to one object. Two hypotheses over
  disjoint source sets can both be true simultaneously.

### The quantity computed

For each hypothesis H the framework computes dimensionless **odds** against the
null, and converts them to probabilities:

```
odds_k = B_n,k × B_phot,k / λ_k

P(H_k | data) = odds_k / (1 + Σ_i odds_i)
```

- **B_n** — positional Bayes factor: do the positions agree, given their errors?
- **B_phot** — photometric Bayes factor: do the brightnesses and colours agree?
- **λ** — spurious rate: how likely is an alignment this good purely by chance?

---

## 5. The Mathematical Framework

```
odds = B_n × B_phot / λ

  B_n = B_pos × [Ω/(4π)]^(n-1)     dimensionless position Bayes factor
  λ   = Ω × geo × ∏ρ_i             dimensionless spurious rate
  Ω   = 4π / (12 nside²)           HEALPix pixel solid angle (sr)

P(H_i | data) = odds_i / (1 + Σ_j odds_j)
```

All three components are pure numbers, so the odds — and hence the posteriors —
are proper probabilities for any n ≥ 2. The unit bookkeeping is checked at the
end of §5.3.

### 5.1 The Positional Bayes Factor (B_pos)

> *Given the position uncertainties, how likely is the observed configuration if
> these sources are one object?*

If n sources are the same object they share one true position, and each observed
position is that truth plus measurement noise. The positions should therefore be
mutually consistent **within their errors** — which is a different requirement
from being close in absolute terms.

**Two sources.** With inverse-variance weights w = 1/σ² and separation ψ:

```
B_pos = 2 × w₁w₂/(w₁ + w₂) × exp[ -w₁w₂ψ² / 2(w₁ + w₂) ]
      = [2/(σ₁² + σ₂²)] × exp[ -ψ² / 2(σ₁² + σ₂²) ]
```

**Caution**: this is the two-catalog Bayes factor of Budavári & Szalay (2008),
**not** a Rayleigh distribution. A Rayleigh PDF carries a leading factor of ψ
and describes the *separation distribution of true matches* — a different
object, easily confused with this one.

**n sources** — the general Budavári & Szalay (2008) formula:

```
B_pos = 2^(n-1) × (∏wᵢ)/(∑wᵢ) × exp[ -∑_{i<j} wᵢwⱼψ²ᵢⱼ / 2∑wᵢ ]
```

- **2^(n-1)** — multiplicity normalization for n sources
- **(∏wᵢ)/(∑wᵢ)** — rewards precisely measured sources
- **exp[…]** — the χ² penalty for positions that disagree

Equivalently, in the covariance form used throughout the literature:

```
B_pos = 2^(n-1) × √[ det(Σ) / ∏ det(Vᵢ) ] × exp(-χ²/2)
```

where Vᵢ is the covariance of source i and Σ = (∑Vᵢ⁻¹)⁻¹ is the covariance of
their weighted mean. For isotropic errors the two forms are identical.

**Physical reading**: compact groups of well-measured sources give large B_pos;
spread-out or poorly-measured groups give small B_pos. Because the dependence on
separation is exponential, position errors matter far more than a linear
intuition suggests.

#### Prior rescaling to the pixel

With weights evaluated in **radians**, B_pos is the Budavári & Szalay *all-sky*
Bayes factor: it assumes the true position is uniformly distributed over the
whole sphere (4π sr). LyRA builds its spurious rate from **per-pixel** source
densities, so the position prior must be rescaled from the sphere to the pixel:

```
B_n = B_pos × [Ω/(4π)]^(n-1)
```

The factor [Ω/(4π)]^(n-1) is itself a pure number — it changes no units. Its
role is to put the position prior on the same footing as the densities entering
λ. For n = 2 the pixel area cancels in the final odds, so results are
independent of the chosen HEALPix resolution; for n ≥ 3 a residual Ω^(n-2)
survives, correctly reflecting that a multi-way coincidence inside a small patch
of sky is rarer than the same coincidence inside a large one.

### 5.2 The Photometric Bayes Factor (B_phot)

> *Do the brightnesses and colours support the association?*

Two populations are modelled empirically from the catalogs themselves:

- **q(m₁, m₂, …)** — the magnitude distribution of **real** counterparts
- **n(m₁, m₂, …)** — the magnitude distribution of **chance** pairs

```
B_phot = q(magnitudes) / n(magnitudes)          (one catalog pair)
B_phot = ∏ q(mᵢ,mⱼ) / n(mᵢ,mⱼ)                  (over all catalog pairs)
```

q is estimated from pairs at small separations, where genuine counterparts
dominate; n is estimated from the catalogs' marginal distributions, i.e. from
pairings that carry no positional information. Reading the result:

- **B_phot > 1** — the colours look like a real multi-wavelength object
- **B_phot < 1** — the colours look like an accidental pairing
- **B_phot = 1** — no photometric information (missing magnitudes, or a flat
  distribution); the hypothesis is then judged on position and density alone

The effect is real and physical: genuine X-ray/optical counterparts occupy
characteristic regions of colour space (X-ray-bright and optically blue for
AGN, X-ray-bright and red for low-mass X-ray binaries), while random pairs show
no such correlation.

### 5.3 The Spurious Association Rate (λ)

> *How often would n unrelated sources line up this well by pure chance?*

```
λ = Ω × geo × ∏ρᵢ

  Ω    = 4π/(12 nside²)                          pixel solid angle (sr)
  geo  = [π × Σσᵢ² × k²]^(n-1) / (n-1)!          search volume (sr^(n-1))
  ∏ρᵢ  = product of local per-catalog densities  (sr^(-n))
  σᵢ   in radians;  k = search radius multiplier
```

**Unit check**: sr × sr^(n-1) × sr^(-n) = 1 — dimensionless for every n.

| Quantity | Meaning |
|----------|---------|
| **geo** | The positional volume within which n sources could align |
| **∏ρᵢ** | Density of opportunities to find one source from each catalog |
| **Ω** | The local sky area over which densities are measured |
| **λ ≪ 1** | Chance alignments are rare here — a good match is meaningful |
| **λ ≫ 1** | The field is crowded — good-looking alignments are expected |

The (n-1)! divisor accounts for the fact that the ordering of the associated
sources carries no meaning.

λ enters the odds as a divisor, so it acts as the **prior**: with prior match
probability P_prior = 1/(1+λ), the prior odds are exactly 1/λ. Positional and
photometric evidence must overcome it. When B_n × B_phot > λ the association is
favoured; when it is smaller, chance is the better explanation.

**B_n and λ answer different questions.** B_n asks *"do these particular
positions agree?"*, using separations and errors. λ asks *"could an agreement
like this happen here by accident?"*, using densities, errors and area. Neither
is sufficient alone — §8 shows the same positions yielding opposite conclusions
in two different density regimes.

**References**: Pineau et al. (2017, A&A, 597, A89, Eq. 74) for the geometric
factor; Budavári & Szalay (2008, ApJ, 679, 301) for the Bayesian framework;
Sutherland & Saunders (1992, MNRAS, 259, 413) for the likelihood-ratio method.

---

## 6. Derivations

### 6.1 The positional Bayes factor

If n sources are one object, they share a true position (α₀, δ₀), and each
observed position follows a 2-D Gaussian:

```
P(αᵢ, δᵢ | α₀, δ₀) = (wᵢ/2π) × exp[ -wᵢ/2 × ψ²ᵢ₀ ]
```

where ψᵢ₀ is the separation from the true position. The best estimate of that
unknown position is the **inverse-variance weighted mean**:

```
α₀ = (∑ wᵢαᵢ)/(∑ wᵢ)          δ₀ = (∑ wᵢδᵢ)/(∑ wᵢ)
```

*(In practice the RA mean must be computed circularly, via
arctan2(∑w sin α, ∑w cos α), or groups straddling α = 0° are mishandled.
Declination weights carry a cos δ factor, since a given angular offset spans
more degrees of RA near the poles.)*

Marginalizing over that unknown true position and normalizing against the null
hypothesis gives the published result:

```
B_pos = 2^(n-1) × (∏wᵢ)/(∑wᵢ) × exp[ -∑_{i<j} wᵢwⱼψ²ᵢⱼ / 2∑wᵢ ]
```

The exponent is the χ² of the configuration about its weighted mean, with
2(n-1) degrees of freedom — 2 per source, minus the 2 spent estimating the
common position.

**What the derivation teaches**:

1. The weighted mean is the optimal position estimator, and the χ² is measured
   about it.
2. The exponential penalty is a direct consequence of the Gaussian error model.
3. Weights encode confidence: a 0.1″ source constrains the association far more
   than a 15″ source.
4. The 2^(n-1) factor accounts for 2 degrees of freedom per additional source.
5. **Units**: the χ² exponent is unit-free — separations and errors may be in
   any consistent unit. The prefactor (∏wᵢ)/(∑wᵢ) is **not** unit-free: it
   carries sr^-(n-1). Weights must therefore be evaluated in radians for B_pos
   to be the all-sky Bayes factor that the [Ω/(4π)]^(n-1) rescaling assumes.

### 6.2 Posterior probabilities

For each hypothesis:

```
odds_k = B_n,k × B_phot,k / λ_k
```

Since prior odds = 1/λ, this product is the **posterior odds** of H_k against
the null — a Bayes factor multiplied by a prior, not a Bayes factor by itself.
Evidence combines multiplicatively; only in log space does it add.

Treating the hypotheses as mutually exclusive alternatives to the null:

```
P(H₀ | data) = 1 / (1 + ∑ᵢ odds_i)
P(H_k | data) = odds_k / (1 + ∑ᵢ odds_i)
```

which sums to unity by construction.

**Two related quantities, easily confused:**

| Quantity | Definition | Property |
|----------|------------|----------|
| **match probability** | odds_k / (1 + odds_k) | H_k versus the **null alone**; independent of what else is in the group |
| **posterior probability** | odds_k / (1 + ∑ᵢ odds_i) | H_k versus the null **and every competing hypothesis** in the group |

The distinction matters. A perfectly good association placed in a group that
also contains one overwhelming hypothesis will have a high match probability but
a suppressed posterior probability, because the normalization is dominated by
its neighbour. Acceptance decisions should therefore use the group-independent
match probability; ranking of competing claims should use the posterior.

A third variant is useful when hypotheses overlap only partially. Normalizing a
hypothesis's odds against **only those hypotheses it conflicts with** — those
sharing at least one source — rather than against the whole group gives a
**conflict-set relative probability**. This is the more faithful quantity for
judging match quality, since two hypotheses over disjoint sources are not
competitors at all and should not dilute one another.

### 6.3 Numerical stability

Odds routinely span hundreds of orders of magnitude, far outside floating-point
range. Every computation is therefore done in log space, and the normalization
uses the log-sum-exp identity:

```
log(∑ exp xᵢ) = x_max + log ∑ exp(xᵢ - x_max)
```

which keeps every exponential argument ≤ 0. The same care is needed for the
determinant prefactor: for large n with sub-arcsecond errors, forming ∏σ⁴
directly underflows to zero, so it is accumulated as 4∑log σ instead.

---

## 7. From Theory to Practice

The framework above is exact but, applied naively, intractable. Four practical
components make it computable at survey scale.

### 7.1 Spatial organization

The sky is divided into equal-area **HEALPix** pixels, which makes processing
parallel (pixels are independent), makes densities local (each pixel supplies
its own ρᵢ for λ), and bounds memory.

Sources near a pixel edge would otherwise lose counterparts that fall just over
the boundary, so each pixel is processed together with a **buffer zone** drawn
from its neighbours.

Within a pixel, sources are linked into **spatial groups** by connected
components over cross-catalog pairs closer than a per-pair search radius:

```
r_AB = k × √(σ_A² + σ_B²)
```

Using a per-pair radius rather than one global radius is important: a single
poorly-localized catalog would otherwise impose its own large radius on every
other pair and inflate groups enormously. Only same-object pairs are linked;
same-catalog links are excluded so that chains of sources within one catalog
cannot merge unrelated groups.

Connected components can still grow too large in dense regions. Oversized
components are split by agglomerative clustering on the **error-weighted**
distance

```
d_eff(i,j) = θ_ij / √(σᵢ² + σⱼ²)
```

so that precise sources must be genuinely close to stay together while
imprecise ones may be further apart. The criterion is symmetric — no catalog is
privileged as the "primary".

### 7.2 Generating hypotheses

For a small group, every valid combination is enumerated exhaustively. This is
exact and is used whenever the group is below a configurable size.

For larger groups, complete enumeration is impossible: with N catalogs and k
candidates each, the count grows as k^(N-1) — for 100 catalogs and k = 6 this is
astronomically beyond reach. LyRA therefore builds hypotheses **incrementally**,
turning O(k^N) into roughly O(N × k):

1. **Harvest** — for each anchor source, collect the top few candidates from
   every other catalog.
2. **Grow** — add candidates one at a time, each time choosing the one that most
   increases log B_pos, and stop when no addition increases it. Termination is
   thus decided by the evidence itself, not by an arbitrary cap.
3. **Refine** — attempt swaps of members for alternatives, accepting only
   improvements, for a bounded number of passes.
4. **Deduplicate** — hypotheses grown from different anchors frequently converge
   on the same source set; identical sets are kept once, retaining the best
   score.

Two details are needed for correctness rather than speed. Candidates must be
harvested by more than plain distance, because a precisely-measured source
slightly further away can contribute more evidence than a poorly-measured
nearer one — the two are ranked differently by distance than by B_pos. And every
**intermediate** hypothesis along the growth path is emitted, not just the final
one: a tight sub-cluster that is only a waypoint on the way to a looser bundle
must be able to compete on its own, or it is lost entirely when the larger
bundle is rejected.

Greedy growth is a good approximation because positional information is
**submodular** — each additional catalog adds less than the last:

```
I(S ∪ {c}) - I(S) ≤ I(T ∪ {c}) - I(T)     for T ⊆ S
```

The catalogs contributing the most evidence are therefore added first, and the
tail of the ranking rarely changes the outcome.

### 7.3 Global assignment

Posterior probabilities are computed per group, but the final catalog must be
globally consistent: **a source may belong to at most one match**. Hypotheses
are ranked by posterior probability and accepted greedily, skipping any whose
sources are already claimed. Accepted matches then pass an acceptance threshold
on the group-independent match probability.

Ties must be broken deterministically. In production a large fraction of
hypotheses sit at the numerical floor with exactly equal scores, so ranking by
score alone would leave the outcome dependent on the order in which parallel
workers happened to finish. Ranking therefore falls back to a signature of the
hypothesis's own source set, which is a property of the data rather than of the
schedule, making runs exactly reproducible.

### 7.4 A known limit of the framework

The model assumes catalogs are **statistically independent**. That assumption
fails for catalogs sharing astrometric heritage — a survey and a re-reduction of
it, or several products derived from the same mission — whose positions can
agree to microarcseconds not because the framework's evidence is strong but
because the measurement is literally the same one.

It also strains for extreme error asymmetry. Because the B_pos prefactor is
dominated by the *worst* error in the set, a source with a 5′ uncertainty
contributes so little positional evidence that a hypothesis including it can
score below the same hypothesis without it — the loosely-localized source is
then dropped even when it sits sub-arcsecond from the others. The framework is
not wrong here: the positional evidence really is weak. But the *empirical*
probability of two unrelated sources landing within a fraction of an arcsecond
is minuscule at any realistic density, and that is knowledge the marginal
density prior λ does not encode.

Both cases are handled outside the Bayesian machinery rather than by distorting
it: a floor for shared-astrometry duplicates, and an optional post-hoc pass that
reattaches such sources when their normalized separation

```
d = separation / √(σ_a² + σ_b²)
```

falls below a small threshold and exactly one candidate match qualifies. This is
the framework's own χ² test applied after the fact (χ² = d²), bounded by a hard
separation ceiling beyond which it never fires. The results record which
associations came from this override, so framework-derived and domain-derived
matches can always be separated in analysis.

---

## 8. A Worked Example

Three sources in one spatial group:

| Source | RA | Dec | σ | Photometry |
|--------|-----|-----|-----|------------|
| X-ray | 150.123° | +2.456° | 2.0″ | F = 1.2×10⁻¹⁴ erg cm⁻² s⁻¹ |
| Optical | 150.125° | +2.459° | 0.5″ | r = 19.3 |
| Infrared | 150.121° | +2.454° | 1.0″ | K = 17.8 |

Pairwise separations: X–O = 3.7″, X–I = 2.8″, O–I = 4.2″.

Four hypotheses compete (plus the null): the three pairs, and the 3-way
association. Take nside = 512 (Ω = 3.99×10⁻⁶ sr), k = 3.0, and photometric
Bayes factors of 2.5 (X–O), 1.8 (X–I) and 3.2 (O–I).

### Positional evidence

The χ² is computed about the weighted mean; weights are evaluated in radians so
that B_pos is the all-sky Bayes factor, then rescaled to the pixel.

| Hypothesis | n | χ² | B_pos (sr^-(n-1)) | B_n |
|------------|---|-----|-------------------|-----|
| H₁ X+O | 2 | 3.22 | 4.00×10⁹ | 1.27×10³ |
| H₂ X+I | 2 | 1.57 | 7.77×10⁹ | 2.47×10³ |
| H₃ O+I | 2 | 14.11 | 5.87×10⁷ | 1.87×10¹ |
| H₄ X+O+I | 3 | 16.42 | 3.75×10¹⁷ | 3.79×10⁴ |

Note H₃: the optical and infrared sources are the two most precisely measured,
so their 4.2″ separation is by far the hardest to explain — the largest χ² of
the three pairs, despite being an unremarkable distance in absolute terms. This
is exactly the discrimination a fixed matching radius cannot provide.

### Density decides the answer

Now the same positions in two different fields. Only the densities change.

**A deep field** — 10³ X-ray, 2×10⁵ optical, 10⁵ infrared sources per deg²:

| Hypothesis | λ | odds | P(H) |
|------------|-----|------|------|
| H₁ X+O | 24.3 | 1.3×10² | 0.004 |
| H₂ X+I | 14.3 | 3.1×10² | 0.010 |
| H₃ O+I | 7.2×10² | 0.08 | 0.000 |
| **H₄ X+O+I** | 17.2 | **3.2×10⁴** | **0.986** |
| H₀ (null) | — | — | 0.000 |

**A crowded field** — every density 50× higher, everything else identical:

| Hypothesis | λ | odds | P(H) |
|------------|-----|------|------|
| H₁ X+O | 6.1×10⁴ | 0.05 | 0.037 |
| H₂ X+I | 3.6×10⁴ | 0.12 | 0.087 |
| H₃ O+I | 1.8×10⁶ | 3×10⁻⁵ | 0.000 |
| H₄ X+O+I | 2.2×10⁶ | 0.25 | 0.177 |
| **H₀ (null)** | — | — | **0.699** |

### Reading the result

In the deep field the 3-way association is overwhelming (98.6%). Its B_pos is
not the largest per source — the 3-way χ² is the highest of the four — but a
chance triple alignment is so much rarer than a chance pair that the ratio
B_n/λ still favours it decisively. This is why 3-way and higher matches are
intrinsically more trustworthy than 2-way ones.

In the crowded field the *same measurements* now most likely mean nothing: the
null hypothesis takes 70% of the probability. Nothing about the positions
changed; only the number of ways to be coincidentally close did.

No fixed matching radius can reproduce this behaviour — which is the entire
argument for the Bayesian treatment.

---

## 9. Interpreting the Output

### Quality tiers

Each association is labelled for easy filtering. Tiers are based on the
conflict-set relative probability (§6.2), so a match is judged against the
hypotheses that genuinely compete with it:

| Tier | Criteria |
|------|----------|
| **SECURE** | p ≥ 0.9, or p ≥ 0.5 with n ≥ 3 catalogs |
| **RELIABLE** | p ≥ 0.5, or p ≥ 0.1 with n ≥ 3 catalogs |
| **POSSIBLE** | p ≥ 0.1 for a 2-way match |
| **UNSURE** | unmatched, though associations for it *were* evaluated |

**Why n-way matters**: a 3-way alignment is far less likely to occur by chance
than a 2-way one, which is why a 3-way match earns a higher tier at the same
probability. The worked example shows this quantitatively — the 3-way had the
worst χ² of the four hypotheses and still won by four orders of magnitude in
odds.

**The UNSURE tier is structural, not a threshold.** A source is UNSURE when it
appeared in at least one multi-source hypothesis and none of those hypotheses
was accepted: an association was genuinely considered and rejected. A source
with no tier at all is a different case — no counterpart was ever considered for
it, because nothing lay within reach. The distinction is useful: UNSURE marks
where the method looked and declined, untiered marks where it never looked.

### Which probability to use

The output reports more than one probability, and they answer different
questions (§6.2). Use the **relative probability** to judge how good a match is,
since it is normalized only against genuine competitors. The
**posterior probability** is normalized across the entire spatial group and is
what ranks hypotheses during assignment; it can be suppressed for a perfectly
sound match that happens to share a group with a much stronger one. Compare like
with like, and prefer the relative probability when filtering a science sample.

---

## 10. Summary

**The problem.** Multi-wavelength surveys observe the same objects with very
different resolutions in fields of varying crowding. Nearest-neighbour matching
cannot weigh precision against coincidence, and fails on all three counts.

**The framework.** Every plausible association, including the null, is assigned
a probability from three ingredients:

```
B_pos = 2^(n-1) × √[det(Σ)/∏det(Vᵢ)] × exp(-χ²/2)     all-sky, radians
B_n   = B_pos × [Ω/(4π)]^(n-1)                         prior rescaled to the pixel
B_phot = ∏ q(mᵢ,mⱼ) / n(mᵢ,mⱼ)                         photometric evidence
λ     = Ω × geo × ∏ρᵢ                                  chance-alignment rate
odds  = B_n × B_phot / λ                               posterior odds vs null
P(H)  = odds / (1 + ∑ odds)                            proper probability
```

**The key ideas.**

1. Weight each source by its own precision, never by a survey-wide radius.
2. Evaluate all configurations at once — subsets and supersets are competing
   physical claims.
3. Let local density set the prior: the same separation means different things
   in sparse and crowded fields.
4. Use photometry when it is informative, and fall back gracefully to B_phot = 1
   when it is not.
5. Resolve conflicts globally, so each source ends up in at most one match.
6. Report probabilities, not verdicts, and preserve enough information for the
   user to make their own cut.

**References**

- Budavári, T. & Szalay, A. S. 2008, ApJ, 679, 301 — Bayesian cross-identification
- Pineau, F.-X. et al. 2017, A&A, 597, A89 — multi-catalog χ² formulation
- Sutherland, W. & Saunders, W. 1992, MNRAS, 259, 413 — likelihood-ratio method
