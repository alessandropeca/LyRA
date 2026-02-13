# LyRA v2.1 vs NWAY (Single-Primary) vs NWAY (10-Primary) - Comparison Report

## 1. Dataset Summary

- **True sources**: 200
- **Catalogs**: 10
- **Total detections**: 15351
- **Real detections**: 1071
- **Noise detections**: 14280

### Per-Catalog Breakdown

| Catalog | Total | Real | Noise | Pos Error (") |
|---------|-------|------|-------|---------------|
| 0 **(primary)** | 100 | 30 | 70 | 15.0 |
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

### Expected N-way Distribution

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

## 3. Test Description

This test compares three approaches:

| Method | Description |
|--------|-------------|
| **LyRA v2.1** | Symmetric Bayesian matching (all catalogs equal) |
| **NWAY (single-primary)** | Catalog 0 as sole primary (15" error, 100 sources) |
| **NWAY (10-primary)** | 10 runs merged (one per catalog as primary) |

The single-primary test reflects NWAY's intended use case: choosing the 
worst-resolution catalog (e.g., X-ray) as primary and matching against 
higher-resolution catalogs. The 10-primary test gives NWAY the best 
possible chance by trying every catalog as primary.

## 4. Results Summary

| Metric | LyRA | NWAY (single) | NWAY (10-primary) |
|--------|------|---------------|-------------------|
| Total matches | 2703 | 153 | 12346 |
| Timing | - | 5.98 seconds | 368.15 seconds |

### N-way Distribution (all matches, no threshold)

| N-way | Expected | LyRA | NWAY (single) | NWAY (10-primary) |
|-------|----------|------|---------------|-------------------|
| 2 | 19 | 2559 | 85 | 11613 |
| 3 | 25 | 28 | 24 | 388 |
| 4 | 18 | 18 | 13 | 89 |
| 5 | 25 | 25 | 2 | 57 |
| 6 | 26 | 14 | 2 | 44 |
| 7 | 20 | 19 | 7 | 42 |
| 8 | 20 | 24 | 7 | 56 |
| 9 | 24 | 13 | 4 | 42 |
| 10 | 8 | 3 | 9 | 15 |

## 5. Head-to-Head Comparison

### Metrics at Key Thresholds

| Threshold | Method | Accepted | Correct | Contam. | False | Completeness | Purity | F1 |
|-----------|--------|----------|---------|---------|-------|--------------|--------|----|
| 0.00 | LyRA | 2703 | 188 | 91 | 2424 | 0.995 | 0.070 | 0.130 |
| 0.00 | NWAY-1 | 153 | 25 | 22 | 106 | 0.211 | 0.163 | 0.184 |
| 0.00 | NWAY-10 | 12346 | 174 | 1269 | 10903 | 1.000 | 0.014 | 0.028 |
| 0.01 | LyRA | 122 | 113 | 7 | 2 | 0.638 | 0.926 | 0.755 |
| 0.01 | NWAY-1 | 153 | 25 | 22 | 106 | 0.211 | 0.163 | 0.184 |
| 0.01 | NWAY-10 | 12346 | 174 | 1269 | 10903 | 1.000 | 0.014 | 0.028 |
| 0.05 | LyRA | 116 | 107 | 7 | 2 | 0.605 | 0.922 | 0.731 |
| 0.05 | NWAY-1 | 153 | 25 | 22 | 106 | 0.211 | 0.163 | 0.184 |
| 0.05 | NWAY-10 | 12346 | 174 | 1269 | 10903 | 1.000 | 0.014 | 0.028 |
| 0.10 | LyRA | 111 | 104 | 6 | 1 | 0.584 | 0.937 | 0.719 |
| 0.10 | NWAY-1 | 153 | 25 | 22 | 106 | 0.211 | 0.163 | 0.184 |
| 0.10 | NWAY-10 | 12346 | 174 | 1269 | 10903 | 1.000 | 0.014 | 0.028 |
| 0.30 | LyRA | 107 | 101 | 6 | 0 | 0.568 | 0.944 | 0.709 |
| 0.30 | NWAY-1 | 103 | 25 | 21 | 57 | 0.205 | 0.243 | 0.223 |
| 0.30 | NWAY-10 | 12260 | 174 | 1232 | 10854 | 1.000 | 0.014 | 0.028 |
| 0.50 | LyRA | 99 | 93 | 6 | 0 | 0.524 | 0.939 | 0.673 |
| 0.50 | NWAY-1 | 60 | 22 | 16 | 22 | 0.189 | 0.367 | 0.250 |
| 0.50 | NWAY-10 | 11807 | 167 | 1111 | 10529 | 1.000 | 0.014 | 0.028 |
| 0.70 | LyRA | 78 | 74 | 4 | 0 | 0.416 | 0.949 | 0.579 |
| 0.70 | NWAY-1 | 44 | 20 | 14 | 10 | 0.178 | 0.455 | 0.256 |
| 0.70 | NWAY-10 | 11351 | 156 | 993 | 10202 | 1.000 | 0.014 | 0.027 |
| 0.90 | LyRA | 62 | 60 | 2 | 0 | 0.330 | 0.968 | 0.492 |
| 0.90 | NWAY-1 | 19 | 8 | 10 | 1 | 0.092 | 0.421 | 0.151 |
| 0.90 | NWAY-10 | 10722 | 131 | 843 | 9748 | 0.995 | 0.012 | 0.024 |
| 0.95 | LyRA | 53 | 52 | 1 | 0 | 0.286 | 0.981 | 0.443 |
| 0.95 | NWAY-1 | 11 | 3 | 7 | 1 | 0.054 | 0.273 | 0.090 |
| 0.95 | NWAY-10 | 10400 | 91 | 773 | 9536 | 0.984 | 0.009 | 0.017 |

## 6. Failure Mode Analysis (threshold >= 0.1)

### Overlap of Correctly Recovered True Sources

- **All three correct**: 15
- **LyRA only**: 6
- **NWAY-single only**: 0
- **NWAY-10 only**: 59
- **LyRA + NWAY-single (not NWAY-10)**: 0
- **LyRA + NWAY-10 (not NWAY-single)**: 83
- **NWAY-single + NWAY-10 (not LyRA)**: 8
- **Neither**: 14

### Single-Primary vs 10-Primary Impact

- Sources found by NWAY-10 but **lost** by NWAY-single: 142
- Sources found by NWAY-single but **not** by NWAY-10: 0

This shows the cost of using a single primary catalog: matches that 
don't involve the primary catalog's sources cannot be found.

## 7. Key Takeaways

1. **NWAY single-primary is limited to matches involving the primary catalog** - 
   associations between non-primary catalogs are missed entirely.
2. **LyRA's symmetric approach** treats all catalogs equally, finding matches 
   regardless of which catalogs are involved.
3. **NWAY's 10-primary workaround** partially addresses this but requires 
   N separate runs and deduplication.
