"""
Quality flags for a LyRA output catalog (lyra_catalog.parquet or .csv).

Adds the flag columns that can be derived from LyRA output alone (positions,
origin and match columns), with the same definitions used in the AGN-DB
release. The columns are added to the catalog in place (no row is removed;
rerunning overwrites them). Run it after the final LyRA run. When the parquet
is updated in place and LyRA's lyra_catalog.csv copy sits next to it, the CSV
is rewritten too, so the two stay identical.

  match_quality_tier          quality_tier in lower case; sources without a tier -> 'isolated'
  match_probability           P_match = B/(1+B) from bayes_factor (NaN for single-catalog sources)
  match_probability_relative  relative_prob (posterior_prob for catalogs without it)
  astrometry_attached         True when the post-greedy reattach added a source to the match
  in_galactic_plane           True when |b| < --b-cut (default 10 deg)
  close_intra_dup_arcsec      separation (arcsec) to the nearest row within --dup-radius
                              (default 1") that shares at least one input catalog, else NaN
  close_intra_dup_partner     row index (in this table) of that neighbour, else <NA>

LyRA never puts two sources of the same catalog in one match, so two rows that
share an input catalog are two separate entries of that catalog. At very small
separations (well below the catalog's position error, e.g. < 0.1") this most
likely means the catalog lists the same object twice (overlapping tiles,
re-detections); LyRA itself only removes exact-coordinate duplicates. At larger
separations they can be genuinely distinct close sources (pairs, blends,
deblended components), so pick the cut according to each catalog's astrometric
precision. Matched rows carry weighted-mean positions, so the separation is
between row positions, not between the catalog's own coordinates.
Class-based flags (stars, galaxy-only) need classifications and are not computed.

Usage:
    python quality_flags.py --config config.yaml            # updates <output_dir>/lyra_catalog.parquet
    python quality_flags.py --catalog results/lyra_catalog.csv
    python quality_flags.py --config config.yaml --out results/flags.parquet   # leave the catalog untouched
"""
import argparse
import json
import os
import numpy as np
import pandas as pd
import yaml
import astropy.units as u
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree

ap = argparse.ArgumentParser(description="Quality flags for a LyRA output catalog")
ap.add_argument("--config", default="config.yaml", help="LyRA run config, used to find output_dir (default: config.yaml)")
ap.add_argument("--catalog", default=None, help="LyRA catalog (default: <output_dir>/lyra_catalog.parquet)")
ap.add_argument("--out", default=None, help="write to this file instead of updating the catalog in place")
ap.add_argument("--b-cut", type=float, default=10.0, help="Galactic latitude cut in degrees (default: 10)")
ap.add_argument("--dup-radius", type=float, default=1.0, help="intra-catalog neighbour search radius in arcsec (default: 1)")
args = ap.parse_args()

# --- paths ---
if args.catalog:
    catalog_path = args.catalog
else:
    with open(args.config) as fh:
        catalog_path = os.path.join(yaml.safe_load(fh)["output_dir"], "lyra_catalog.parquet")
out_path = args.out or catalog_path

df = pd.read_parquet(catalog_path) if catalog_path.lower().endswith(".parquet") else pd.read_csv(catalog_path)
n = len(df)
print(f"{catalog_path}: {n:,} rows")

# --- match quality ---
tier_map = {"SECURE": "secure", "RELIABLE": "reliable", "POSSIBLE": "possible", "UNSURE": "unsure"}
df["match_quality_tier"] = pd.Categorical(df["quality_tier"].map(tier_map).fillna("isolated"),
                                          categories=["secure", "reliable", "possible", "unsure", "isolated"])
bayes = pd.to_numeric(df["bayes_factor"], errors="coerce").to_numpy(dtype=float)
with np.errstate(all="ignore"):
    p_match = bayes / (1.0 + bayes)
p_match[np.isinf(bayes)] = 1.0                       # overflowed odds
df["match_probability"] = p_match
df["match_probability_relative"] = df["relative_prob"] if "relative_prob" in df else df["posterior_prob"]
df["astrometry_attached"] = df["astrometric_coincidence_attached_sources"].notna()

# --- galactic plane ---
ra = pd.to_numeric(df["ra"], errors="coerce").to_numpy(dtype=float)
dec = pd.to_numeric(df["dec"], errors="coerce").to_numpy(dtype=float)
b = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs").galactic.b.deg
df["in_galactic_plane"] = np.abs(b) < args.b_cut

# --- intra-catalog close neighbours ---
valid = np.where(np.isfinite(ra) & np.isfinite(dec))[0]
ra_r, dec_r = np.deg2rad(ra[valid]), np.deg2rad(dec[valid])
xyz = np.column_stack([np.cos(dec_r) * np.cos(ra_r), np.cos(dec_r) * np.sin(ra_r), np.sin(dec_r)])
pairs = cKDTree(xyz).query_pairs(np.deg2rad(args.dup_radius / 3600.0), output_type="ndarray")
i, j = valid[pairs[:, 0]], valid[pairs[:, 1]]
print(f"pairs within {args.dup_radius}\": {len(i):,}")

# keep pairs that share at least one input catalog (origin = JSON list of catalog ids)
origin = df["origin"].to_numpy()
intra = np.array([not set(json.loads(origin[a])).isdisjoint(json.loads(origin[c])) for a, c in zip(i, j)], dtype=bool)
i, j = i[intra], j[intra]
print(f"  of which intra-catalog: {len(i):,}")

# haversine separation in arcsec
dra, ddec = np.deg2rad(ra[j] - ra[i]), np.deg2rad(dec[j] - dec[i])
hav = np.sin(ddec / 2) ** 2 + np.cos(np.deg2rad(dec[i])) * np.cos(np.deg2rad(dec[j])) * np.sin(dra / 2) ** 2
sep = 2 * np.degrees(np.arcsin(np.sqrt(hav))) * 3600.0

# nearest neighbour per row; on equal separation the first pair found wins
nb_row, nb_partner = np.concatenate([i, j]), np.concatenate([j, i])
nb_sep, nb_order = np.concatenate([sep, sep]), np.concatenate([np.arange(len(i))] * 2)
srt = np.lexsort((nb_order, nb_sep, nb_row))
nb_row, nb_partner, nb_sep = nb_row[srt], nb_partner[srt], nb_sep[srt]
first = np.unique(nb_row, return_index=True)[1]
best_sep = np.full(n, np.nan)
best_partner = np.full(n, -1, dtype=np.int64)
best_sep[nb_row[first]] = nb_sep[first]
best_partner[nb_row[first]] = nb_partner[first]
df["close_intra_dup_arcsec"] = best_sep
partner = pd.array(best_partner, dtype="Int64")
partner[best_partner < 0] = pd.NA
df["close_intra_dup_partner"] = partner

# --- summary + save ---
print("\nmatch_quality_tier:", df["match_quality_tier"].value_counts(sort=False).to_dict())
print(f"astrometry_attached: {int(df['astrometry_attached'].sum()):,}")
print(f"in_galactic_plane (|b| < {args.b_cut}): {int(df['in_galactic_plane'].sum()):,} ({df['in_galactic_plane'].mean() * 100:.1f}%)")
print(f"rows with an intra-catalog neighbour within {args.dup_radius}\": {int(np.isfinite(best_sep).sum()):,}")
for thresh in (0.001, 0.01, 0.1, 1.0):
    print(f"  < {thresh:>6}\": {int(np.sum(best_sep < thresh)):>10,}")

# write to a temporary file first, so a crash never leaves a half-written catalog
tmp_path = out_path + ".tmp"
if out_path.lower().endswith(".csv"):
    df.to_csv(tmp_path, index=False)
else:
    df.to_parquet(tmp_path, index=False)
os.replace(tmp_path, out_path)
print(f"\nSaved {out_path}")

# keep LyRA's CSV copy in sync when the parquet catalog was updated in place
csv_twin = os.path.splitext(catalog_path)[0] + ".csv"
if args.out is None and catalog_path.lower().endswith(".parquet") and os.path.exists(csv_twin):
    df.to_csv(csv_twin + ".tmp", index=False)
    os.replace(csv_twin + ".tmp", csv_twin)
    print(f"Saved {csv_twin}")
