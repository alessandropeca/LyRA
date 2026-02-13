# LyRA v2.1 vs NWAY - Comparison Report

## 1. Dataset Summary

- **True sources**: 200
- **Catalogs**: 10
- **Total detections**: 15351
- **Real detections**: 1071
- **Noise detections**: 14280

### Per-Catalog Breakdown

| Catalog | Total | Real | Noise | Pos Error (") |
|---------|-------|------|-------|---------------|
| 0 | 100 | 30 | 70 | 15.0 |
| 1 | 472 | 122 | 350 | 8.0 |
| 2 | 808 | 108 | 700 | 2.0 |
| 3 | 1518 | 118 | 1400 | 0.5 |
| 4 | 3618 | 118 | 3500 | 0.1 |
| 5 | 2211 | 111 | 2100 | 1.0 |
| 6 | 1163 | 113 | 1050 | 3.0 |
| 7 | 676 | 116 | 560 | 5.0 |
| 8 | 2918 | 118 | 2800 | 0.3 |
| 9 | 1867 | 117 | 1750 | 0.8 |

## 2. Ground Truth Baseline

- **True sources detectable in 2+ catalogs**: 185

### Expected N-way Distribution (from ground truth)

| N-way | Count |
|-------|-------|
| 1 | 9 |
| 2 | 19 |
| 3 | 25 |
| 4 | 18 |
| 5 | 25 |
| 6 | 26 |
| 7 | 20 |
| 8 | 20 |
| 9 | 24 |
| 10 | 8 |

## 3. LyRA Results Summary

- **Total matches**: 2714
  - 2-way: 2583
  - 3-way: 18
  - 4-way: 12
  - 5-way: 18
  - 6-way: 20
  - 7-way: 26
  - 8-way: 25
  - 9-way: 9
  - 10-way: 3

## 4. NWAY Results Summary

- **Total matches**: 12346
- **Total time**: 368.15 seconds
  - 2-way: 11613
  - 3-way: 388
  - 4-way: 89
  - 5-way: 57
  - 6-way: 44
  - 7-way: 42
  - 8-way: 56
  - 9-way: 42
  - 10-way: 15

## 5. Head-to-Head Comparison

### Metrics at Key Thresholds

| Threshold | Method | Accepted | Correct | Contaminated | False | Completeness | Purity | F1 |
|-----------|--------|----------|---------|--------------|-------|--------------|--------|----|
| 0.00 | LyRA | 2714 | 194 | 96 | 2424 | 0.995 | 0.071 | 0.133 |
| 0.00 | NWAY | 12346 | 174 | 1269 | 10903 | 1.000 | 0.014 | 0.028 |
| 0.01 | LyRA | 1051 | 177 | 54 | 820 | 0.978 | 0.168 | 0.287 |
| 0.01 | NWAY | 12346 | 174 | 1269 | 10903 | 1.000 | 0.014 | 0.028 |
| 0.05 | LyRA | 557 | 170 | 26 | 361 | 0.941 | 0.305 | 0.461 |
| 0.05 | NWAY | 12346 | 174 | 1269 | 10903 | 1.000 | 0.014 | 0.028 |
| 0.10 | LyRA | 410 | 168 | 21 | 221 | 0.935 | 0.410 | 0.570 |
| 0.10 | NWAY | 12346 | 174 | 1269 | 10903 | 1.000 | 0.014 | 0.028 |
| 0.30 | LyRA | 228 | 147 | 11 | 70 | 0.805 | 0.645 | 0.716 |
| 0.30 | NWAY | 12260 | 174 | 1232 | 10854 | 1.000 | 0.014 | 0.028 |
| 0.50 | LyRA | 155 | 120 | 6 | 29 | 0.659 | 0.774 | 0.712 |
| 0.50 | NWAY | 11807 | 167 | 1111 | 10529 | 1.000 | 0.014 | 0.028 |
| 0.70 | LyRA | 108 | 90 | 4 | 14 | 0.497 | 0.833 | 0.623 |
| 0.70 | NWAY | 11351 | 156 | 993 | 10202 | 1.000 | 0.014 | 0.027 |
| 0.90 | LyRA | 66 | 60 | 3 | 3 | 0.335 | 0.909 | 0.490 |
| 0.90 | NWAY | 10722 | 131 | 843 | 9748 | 0.995 | 0.012 | 0.024 |
| 0.95 | LyRA | 57 | 52 | 3 | 2 | 0.292 | 0.912 | 0.442 |
| 0.95 | NWAY | 10400 | 91 | 773 | 9536 | 0.984 | 0.009 | 0.017 |

### N-way Match Distribution (threshold >= 0.1)

| N-way | Expected | LyRA | NWAY |
|-------|----------|------|------|
| 2 | 19 | 279 | 11613 |
| 3 | 25 | 18 | 388 |
| 4 | 18 | 12 | 89 |
| 5 | 25 | 18 | 57 |
| 6 | 26 | 20 | 44 |
| 7 | 20 | 26 | 42 |
| 8 | 20 | 25 | 56 |
| 9 | 24 | 9 | 42 |
| 10 | 8 | 3 | 15 |

## 6. Key Architectural Differences

| Feature | LyRA v2.1 | NWAY |
|---------|-----------|------|
| Matching approach | Symmetric (all catalogs equal) | Primary-catalog-based |
| Hypothesis generation | Spatial groups + exhaustive/KNN | Cross-product within search radius |
| Position likelihood | Pineau et al. 2017 (chi-squared) | Bayesian distance (log Bayes factor) |
| Prior | Symmetric density prior | Completeness-based prior |
| N-way matching | Native N-way (any combination) | Primary must be present |
| Spatial indexing | HEALPix + connected components | HEALPix cross-product |

**Note**: To make NWAY symmetric, we ran it 10 times (once per catalog as primary) and merged results. Standard NWAY usage picks one primary catalog.

## 7. Failure Mode Analysis

At threshold >= 0.1:
- **Both correct**: 153 true sources
- **LyRA only**: 14 true sources
- **NWAY only**: 12 true sources
- **Neither**: 6 true sources
