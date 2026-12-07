"""
Stage 4.5 — self-consistent estimate of the LyRA prior completeness f_S.

LyRA's prior odds for an association of the catalog set S are (Budavári &
Szalay 2008, Eqs. 25-26; lyra_main.calculate_log_prior_odds)

    rho* / prod(rho_i),   rho* = f_S * min(rho_i)

f_S is the fraction of the sparsest participating catalog's sources that are
true associations with exactly the catalogs in S. Budavári & Szalay (2008,
Sect. V.3) fix the prior self-consistently: the sum of the posteriors must
equal the number of true associations, solved iteratively from
N* = min{N_i} (i.e. f = 1). This script does exactly that, on the hypotheses
LyRA has just scored, WITHOUT re-running LyRA: the prior only adds
log f_S to each hypothesis' log odds, while B_pos and B_phot are stored.

Per iteration:
  1. log O = log B_pos - (n-1) log 4pi + log B_phot + log f_S
             + min log rho - sum log rho          (same as lyra_main.py)
  2. group normalisation + LyRA's global greedy assignment (same tie-break)
  3. N_S = sum of P_match over accepted associations whose catalog set is S
  4. E_S = sum over HEALPix pixels where every catalog of S has sources of
           min_i(number of sources of catalog i in the pixel)
           (the most associations of set S the sparsest catalog allows)
  5. f_S = clip(N_S / E_S, F_MIN, 1) for sets with >= MIN_COUNT accepted
     associations; the rarer sets are pooled by number of catalogs n and get
     f_n = clip(sum N_S / sum E_S, F_MIN, 1) over the rare sets with n catalogs
     (since 2026-10-03; before, the N_S-weighted median of the estimated sets).
     2026-11-30: MIN_COUNT 30 -> 20 (f_S measured to better than 0.1 dex, comparable to the
     precision of the local densities) and no floor (F_MIN is a numerical guard); tested offline
     on BAT/BASS, 4FGL/4LAC, 3LAC, eRASS1, Stripe 82X DR3 and C-COSMOS counterparts (NEW_CHANGES.md).
until the N-weighted mean |delta log10 f| < TOL_DEX, or MAX_ITER.

rho_i (2026-11-29): with density_estimator 'split' in the run config, the per-source
densities are read from the run's output_dir/source_local_density.parquet (written by
LyRA, adaptive split-test cells), so both use identical values; with 'pixel' they are
rebuilt as sources in the pixel / pixel area. E_S always uses the pixel counts.

The first iteration starts from the table the run itself used, so the report
also says whether that run was already self-consistent.

Inputs  : the run config (--config, default config.yaml), the run's
          all_hypotheses.parquet + hypothesis_encoded_ids.bin/offsets.bin
          (persist_hypothesis_source_ids: true), and the input catalogs
          (re-read to rebuild per-source pixels and per-pixel densities
          exactly as lyra_main.load_catalogs / process_catalog /
          precompute_pixel_densities_and_coverage do).
Outputs : OUT/prior_completeness.json   -> set as prior_completeness_file for the NEXT LyRA run
          OUT/prior_completeness_<YYYYMMDD>.json (dated copy)
          OUT/prior_completeness_table.csv (per-set N, E, f, iterations)
          with OUT = --out-dir (default: the run's output_dir)
          stdout report

name: estimate_prior_completeness.py
date created: 2026-09-28
"""

import json
import os
import shutil
import sys
import time
from datetime import date

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import yaml
import astropy.units as u
from astropy.coordinates import Longitude, Latitude
from astropy_healpix import HEALPix

RUN_CONFIG = "config.yaml"
TABLE_OUT = CSV_OUT = None   # set in main() from --out-dir

MIN_COUNT = 20        # accepted associations needed to estimate f_S of a set: Poisson precision
                      # 0.434/sqrt(20) = 0.097 dex, i.e. f_S to better than 0.1 dex (2026-11-30; was 30)
F_MIN = 1e-12         # numerical guard only (2026-11-30; was a floor of 1e-3 that set every pooled value)
TOL_DEX = 0.002       # convergence: N-weighted mean |delta log10 f_S|
MAX_ITER = 8
LOG4PI = np.log(4.0 * np.pi)

T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:7.0f}s]", *a, flush=True)


# ---------------------------------------------------------------------------
# greedy assignment (lyra_main.py Phase 2): numba when available, else Python
# ---------------------------------------------------------------------------
try:
    from numba import njit

    @njit(cache=True)
    def _greedy(order, off, keys, nkeys):
        used = np.zeros(nkeys, dtype=np.bool_)
        sel = np.zeros(len(off) - 1, dtype=np.bool_)
        for r in range(len(order)):
            i = order[r]
            s, e = off[i], off[i + 1]
            if e - s > 1:
                clash = False
                for q in range(s, e):
                    if used[keys[q]]:
                        clash = True
                        break
                if clash:
                    continue
                for q in range(s, e):
                    used[keys[q]] = True
            sel[i] = True
        return sel
    GREEDY_IMPL = "numba"
except ImportError:
    def _greedy(order, off, keys, nkeys):
        used = bytearray(nkeys)
        sel = np.zeros(len(off) - 1, dtype=np.bool_)
        offl = off.tolist()
        keyl = keys.tolist()
        for i in order.tolist():
            s, e = offl[i], offl[i + 1]
            if e - s > 1:
                ks = keyl[s:e]
                if any(used[k] for k in ks):
                    continue
                for k in ks:
                    used[k] = 1
            sel[i] = True
        return sel
    GREEDY_IMPL = "python"


def mix64(x):
    """SplitMix64 finalizer, identical to lyra_main._mix64 (tie-break)."""
    z = x.astype(np.uint64)
    z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return z ^ (z >> np.uint64(31))


# ---------------------------------------------------------------------------
# 1. rebuild per-source pixels and per-(pixel, catalog) densities
# ---------------------------------------------------------------------------
def rebuild_sources(cfg):
    """Replicates lyra_main.load_catalogs (dedup, pos_error sanitising,
    source_id = row after dedup), process_catalog (ring pixel at nside) and
    precompute_pixel_densities_and_coverage (rho = sources in the pixel / pixel area,
    since 2026-10-02). The positional errors are not needed for the densities any more
    but are still sanitised exactly as LyRA does, to keep the source_id mapping identical."""
    nside = cfg["healpix_nside"]
    omega = 4 * np.pi / (12 * nside ** 2)
    hp = {1: HEALPix(nside=nside, order="ring", frame="icrs")}
    parts = []
    for i, fp in enumerate(cfg["catalog_files"]):
        pe = cfg["position_errors"][i]
        cols = [cfg["ra_columns"][i], cfg["dec_columns"][i]] + ([pe] if isinstance(pe, str) else [])
        df = (pd.read_parquet(fp, columns=cols) if fp.lower().endswith(".parquet")
              else pd.read_csv(fp, usecols=cols))
        if len(df) == 0:
            continue
        df = df.rename(columns={cfg["ra_columns"][i]: "ra", cfg["dec_columns"][i]: "dec"})
        df = df[~df.duplicated(subset=["ra", "dec"], keep="first")].reset_index(drop=True)
        if isinstance(pe, str):
            pos = pd.to_numeric(df[pe], errors="coerce")
        else:
            pos = pd.Series(float(pe), index=df.index)
        bad = ~np.isfinite(pos) | (pos <= 0)
        if bad.any():
            pos[bad] = float(pos[~bad].median()) if (~bad).any() else float(cfg["angular_resolutions"][i])
        lon = Longitude(df["ra"].values, unit=u.deg)
        lat = Latitude(df["dec"].values, unit=u.deg)
        out = pd.DataFrame({"cat": np.int16(i), "sid": np.arange(len(df), dtype=np.int64),
                            "pos_error": pos.values.astype(np.float64)})
        out["pix"] = hp[1].lonlat_to_healpix(lon, lat).astype(np.int64)
        parts.append(out)
    src = pd.concat(parts, ignore_index=True)
    dens = src.groupby(["pix", "cat"], sort=False).agg(n=("sid", "size")).reset_index()
    dens["rho"] = dens["n"].values / omega
    return src[["cat", "sid", "pix"]], dens[["pix", "cat", "n", "rho"]]


# ---------------------------------------------------------------------------
# table I/O (keys are catalog FILE NAMES, so reordering catalogs is safe)
# ---------------------------------------------------------------------------
def load_used_table(cfg, names):
    """log f per catalog set as used by the run: (dict frozenset(cat ids) -> log f,
    dict n -> log f default, scalar log f)."""
    log_scalar = np.log(cfg.get("prior_completeness", 1.0))
    path = cfg.get("prior_completeness_file")
    if not path or not os.path.exists(path):
        return {}, {}, log_scalar, None
    with open(path) as fh:
        t = json.load(fh)
    idx = {nm: i for i, nm in enumerate(names)}
    table = {}
    for key, f in t["table"].items():
        ids = [idx.get(nm) for nm in key.split("|")]
        if None not in ids:
            table[frozenset(ids)] = np.log(f)
    default = {int(k): np.log(v) for k, v in t["default_by_n"].items()}
    return table, default, log_scalar, path


def used_log_f(cats, n, table_used, default_used, log_scalar):
    """log f_S exactly as lyra_main.calculate_log_prior_odds resolves it: table entry,
    else default for n, else the default of the largest n; scalar when no table."""
    if not table_used and not default_used:
        return log_scalar
    v = table_used.get(cats)
    if v is not None:
        return v
    return default_used.get(n, default_used[max(default_used)])


def main():
    global TABLE_OUT, CSV_OUT
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--config", default=RUN_CONFIG, help="LyRA run config (default: config.yaml)")
    ap.add_argument("--out-dir", default=None, help="where to write the table (default: the run's output_dir)")
    ap.add_argument("--skip-check", action="store_true",
                    help="offline use only: skip the check against the run's stored prior (needed when the "
                         "density rule changed after the run). Never use in the pipeline.")
    args = ap.parse_args()
    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)
    out_dir = os.path.join(cfg["output_dir"], "")
    table_dir = args.out_dir or out_dir
    os.makedirs(table_dir, exist_ok=True)
    TABLE_OUT = os.path.join(table_dir, "prior_completeness.json")
    CSV_OUT = os.path.join(table_dir, "prior_completeness_table.csv")
    names = [os.path.basename(p) for p in cfg["catalog_files"]]
    ncat = len(names)
    assert ncat <= 128, "catalog-set bitmask supports at most 128 catalogs"
    minb = cfg.get("min_bayes_factor_threshold", 1e-6)
    log_accept = np.log(cfg.get("acceptance_threshold", cfg.get("posterior_probability_threshold", 0.05)))
    new_prior_run = "prior_completeness" in cfg
    log(f"run config {args.config}: {ncat} catalogs, output {out_dir}; greedy = {GREEDY_IMPL}")
    log("prior model of the run:", "Budavari-Szalay rho*/prod(rho) (2026-09-28+)" if new_prior_run
        else "legacy Omega/lambda prior (pre-2026-09-28): used only as input, f starts at 1")

    # ---- hypotheses ------------------------------------------------------
    with open(out_dir + "hypothesis_ids_meta.json") as fh:
        meta = json.load(fh)
    shift = meta["encode_shift"]
    enc = np.fromfile(out_dir + "hypothesis_encoded_ids.bin", dtype=np.int64)
    off = np.fromfile(out_dir + "hypothesis_offsets.bin", dtype=np.int64)
    sizes = np.diff(off)
    starts = off[:-1]
    t = pq.read_table(out_dir + "all_hypotheses.parquet",
                      columns=["n_catalogs", "B_pos", "B_phot", "log_B_total", "group_id",
                               "max_separation", "prior", "posterior_probability"])
    n = t.column("n_catalogs").to_numpy().astype(np.int64)
    assert len(n) == len(sizes) and (n == sizes).all(), "hypothesis files are not row-aligned"
    bpos = t.column("B_pos").to_numpy()
    bphot = t.column("B_phot").to_numpy()
    lo_run = t.column("log_B_total").to_numpy()
    gid = t.column("group_id").to_numpy()
    maxsep = t.column("max_separation").to_numpy()
    prior_col = t.column("prior").to_numpy()
    post_run = t.column("posterior_probability").to_numpy()
    del t
    _, g_inv = np.unique(gid, return_inverse=True)
    del gid
    ng = int(g_inv.max()) + 1
    lbpos = np.log(np.maximum(bpos, 1e-300))
    lbphot = np.where(bphot > 0, np.log(np.where(bphot > 0, bphot, 1.0)), 0.0)
    floored = (maxsep < 1e-3) & (np.abs(lo_run - np.log(1e3)) < 1e-12)
    early = bpos < minb
    log(f"hypotheses {len(n):,}, groups {ng:,}, member ids {len(enc):,}")

    # ---- per-member density (own pixel) ----------------------------------
    src, dens = rebuild_sources(cfg)
    log(f"rebuilt {len(src):,} input sources and {len(dens):,} (pixel, catalog) density cells")
    M = int(src.sid.max()) + 1
    row_of = np.full(ncat * M, -1, dtype=np.int64)
    row_of[src.cat.values.astype(np.int64) * M + src.sid.values] = np.arange(len(src))
    mcat = enc // shift
    mrow = row_of[mcat * M + enc % shift]
    assert (mrow >= 0).all(), "hypothesis member not found among rebuilt input sources"
    mrho = None
    if cfg.get("density_estimator", "pixel") == "split":
        ld = pq.read_table(out_dir + "source_local_density.parquet").to_pandas()
        rows = row_of[ld.catalog_id.values.astype(np.int64) * M + ld.source_id.values]
        assert (rows >= 0).all() and len(ld) == len(src), "LyRA local densities do not match the rebuilt sources"
        rho_src = np.full(len(src), np.nan)
        rho_src[rows] = ld.local_density.values
        assert np.isfinite(rho_src).all() and (rho_src > 0).all()
        mrho = rho_src[mrow]
        log(f"densities: split-test values read from LyRA ({len(ld):,} sources)")
        del ld, rows, rho_src
    del row_of
    mpix = src.pix.values[mrow]
    del mrow, src
    dkey = dens.pix.values * 256 + dens.cat.values.astype(np.int64)
    o = np.argsort(dkey)
    dkey, drho = dkey[o], dens.rho.values[o]
    if mrho is not None:
        lr = np.log(mrho)
        del mrho
    else:
        key = mpix * 256 + mcat
        j = np.minimum(np.searchsorted(dkey, key), len(dkey) - 1)
        lr = np.log(np.maximum(np.where(dkey[j] == key, drho[j], 0.0), 1e-10))
        del j, key
    del o
    n_floor = int((lr <= np.log(1e-10) + 1e-9).sum())
    log(f"per-member own-pixel densities: floor hit for {n_floor} members (expected 0)")
    sum_lr = np.add.reduceat(lr, starts)
    min_lr = np.minimum.reduceat(lr, starts)
    del lr

    # ---- catalog set of every hypothesis ----------------------------------
    one = np.uint64(1)
    lo_bits = np.where(mcat < 64, np.left_shift(one, np.minimum(mcat, 63).astype(np.uint64)), np.uint64(0))
    hi_bits = np.where(mcat >= 64, np.left_shift(one, np.maximum(mcat - 64, 0).astype(np.uint64)), np.uint64(0))
    lo = np.bitwise_or.reduceat(lo_bits, starts)
    hi = np.bitwise_or.reduceat(hi_bits, starts)
    del lo_bits, hi_bits
    order = np.lexsort((lo, hi))
    new = np.empty(len(order), dtype=bool)
    new[0] = True
    new[1:] = (lo[order][1:] != lo[order][:-1]) | (hi[order][1:] != hi[order][:-1])
    combo = np.empty(len(order), dtype=np.int64)
    combo[order] = np.cumsum(new) - 1
    ncombo = int(combo.max()) + 1
    first = order[new]
    c_lo, c_hi = lo[first], hi[first]
    c_n = n[first]
    del order, new, lo, hi, first

    def combo_cats(c):
        bl, bh = int(c_lo[c]), int(c_hi[c])
        return [b for b in range(64) if bl >> b & 1] + [64 + b for b in range(64) if bh >> b & 1]

    log(f"distinct catalog sets among hypotheses: {ncombo:,}")

    # ---- log f used by the run, per hypothesis -----------------------------
    table_used, default_used, log_scalar, used_path = load_used_table(cfg, names)
    c_logf = np.full(ncombo, log_scalar)
    if table_used or default_used:
        for c in range(ncombo):
            c_logf[c] = used_log_f(frozenset(combo_cats(c)), int(c_n[c]), table_used, default_used, log_scalar)
    log("f used by the run:", used_path or f"scalar prior_completeness = {np.exp(log_scalar):g}")
    if not new_prior_run:
        c_logf[:] = 0.0              # legacy run: start the iteration from f = 1

    # consistency check of the rebuilt densities against the run (new-format runs only)
    base_lo = lbpos - (n - 1) * LOG4PI + lbphot + min_lr - sum_lr
    if args.skip_check:
        log("CHECK against the run's stored prior SKIPPED (--skip-check: offline re-estimation)")
    elif new_prior_run:
        pred = c_logf[combo] + min_lr - sum_lr
        ok = ~early & np.isfinite(prior_col)
        bad = np.abs(pred[ok] - prior_col[ok]) > 1e-6
        log(f"CHECK rebuilt prior vs the run's stored 'prior' column: "
            f"{bad.sum():,} of {ok.sum():,} rows differ by > 1e-6")
        if bad.mean() > 1e-3:
            sys.exit("ERROR: rebuilt densities do not reproduce the run; the estimate would be wrong.")
    del prior_col, min_lr, sum_lr

    # ---- expected slots E_S -----------------------------------------------
    cells = {}
    for c_id, grp in dens.groupby("cat"):
        g2 = grp.sort_values("pix")
        cells[int(c_id)] = (g2.pix.values, g2.n.values.astype(np.int64))
    del dens
    E_cache = {}

    def expected_slots(c):
        if c in E_cache:
            return E_cache[c]
        cats = combo_cats(c)
        pix = cells[cats[0]][0]
        for k in cats[1:]:
            pix = np.intersect1d(pix, cells[k][0], assume_unique=True)
            if len(pix) == 0:
                break
        if len(pix) == 0:
            E_cache[c] = 0.0
            return 0.0
        m = np.full(len(pix), np.iinfo(np.int64).max)
        for k in cats:
            p, cnt = cells[k]
            m = np.minimum(m, cnt[np.searchsorted(p, pix)])
        E_cache[c] = float(m.sum())
        return E_cache[c]

    # ---- greedy ingredients -------------------------------------------------
    mixed = mix64(enc)
    xor_sig = np.bitwise_xor.reduceat(mixed, starts)
    sum_sig = np.add.reduceat(mixed, starts)
    del mixed
    keys = mcat * M + enc % shift
    del enc, mcat, mpix
    nkeys = int(keys.max()) + 1

    def select(lo_v):
        gmax = np.full(ng, -np.inf)
        np.maximum.at(gmax, g_inv, lo_v)
        gmax = np.maximum(gmax, 0.0)
        s = np.bincount(g_inv, weights=np.exp(lo_v - gmax[g_inv]), minlength=ng)
        post = np.exp(np.clip(lo_v - (gmax + np.log(np.exp(-gmax) + s))[g_inv], -700, 0))
        sel = _greedy(np.lexsort((sum_sig, xor_sig, post))[::-1], off, keys, nkeys)
        return sel & (lo_v >= log_accept)

    def odds(logf_combo):
        lo_v = np.clip(base_lo + logf_combo[combo], -700, 700)
        lo_v = np.maximum(lo_v, np.log(1e-300))
        lo_v[early] = np.log(1e-300)
        lo_v[floored] = np.maximum(lo_v[floored], np.log(1e3))
        return lo_v

    # the run's own selection, for the final comparison
    acc_run = _greedy(np.lexsort((sum_sig, xor_sig, post_run))[::-1], off, keys, nkeys) & (lo_run >= log_accept)
    del post_run

    # ---- self-consistent iteration -----------------------------------------
    logf = c_logf.copy()
    history = []
    converged = False
    for it in range(1, MAX_ITER + 1):
        lo_v = odds(logf)
        acc = select(lo_v)
        pm = 1.0 / (1.0 + np.exp(-np.clip(lo_v, -700, 700)))
        N_w = np.bincount(combo[acc], weights=pm[acc], minlength=ncombo)
        N_h = np.bincount(combo[acc], minlength=ncombo)
        est = np.flatnonzero(N_h >= MIN_COUNT)
        E = np.array([expected_slots(c) for c in est])
        f_est = np.clip(np.where(E > 0, N_w[est] / np.where(E > 0, E, 1), 1.0), F_MIN, 1.0)
        new_logf = np.empty(ncombo)
        # Default for the rare sets (accepted in fewer than MIN_COUNT associations):
        # they are pooled by number of catalogs and measured like the others,
        # f_n = sum N_S / sum E_S over the rare sets with n catalogs (2026-10-03;
        # was the N-weighted median of the estimated sets, set by the largest ones).
        rare = np.flatnonzero((N_h >= 1) & (N_h < MIN_COUNT))
        E_rare = np.array([expected_slots(c) for c in rare])
        default = {}
        for k in np.unique(c_n):
            sel_k = c_n[rare] == k
            if sel_k.any() and E_rare[sel_k].sum() > 0:
                default[int(k)] = float(np.clip(N_w[rare][sel_k].sum() / E_rare[sel_k].sum(), F_MIN, 1.0))
        if not default:  # no rare set accepted at all (only in tiny test patches)
            default = {int(np.min(c_n)): F_MIN}
        for k in np.unique(c_n):
            if int(k) not in default:
                default[int(k)] = default[max(d for d in default if d <= k)] if any(d <= k for d in default) \
                    else default[min(default)]
        new_logf[:] = np.log([default[int(k)] for k in c_n])
        new_logf[est] = np.log(f_est)
        w_all = N_w[est] / N_w[est].sum()
        dmean = float(np.sum(w_all * np.abs(new_logf[est] - logf[est]))) / np.log(10)
        dmax = float(np.max(np.abs(new_logf[est] - logf[est]))) / np.log(10)
        history.append(dict(iteration=it, accepted=int(acc.sum()), sets_estimated=int(len(est)),
                            dmean_dex=dmean, dmax_dex=dmax))
        log(f"iteration {it}: accepted {acc.sum():,}; sets estimated {len(est):,} "
            f"(covering {N_h[est].sum() / acc.sum():.1%} of accepted); "
            f"weighted mean |dlog10 f| {dmean:.4f} dex, max {dmax:.3f} dex; "
            f"default f by n: " + ", ".join(f"{k}:{v:.3f}" for k, v in sorted(default.items())[:6]))
        logf = new_logf
        if dmean < TOL_DEX:
            converged = True
            break

    # ---- report ------------------------------------------------------------
    lo_final = odds(logf)
    acc_final = select(lo_final)
    d_run = np.abs(logf - c_logf)
    w_run = np.bincount(combo[acc_final], minlength=ncombo).astype(float)
    ch = acc_run ^ acc_final
    moved = np.unique(keys[np.repeat(ch, sizes)]).size
    log("CONVERGED" if converged else f"WARNING: not converged after {MAX_ITER} iterations")
    log(f"compared with the prior the run used: N-weighted mean |dlog10 f| "
        f"{np.sum(w_run * d_run) / w_run.sum() / np.log(10):.3f} dex; "
        f"associations run -> self-consistent: lost {(acc_run & ~acc_final).sum():,}, "
        f"gained {(acc_final & ~acc_run).sum():,}; input entries with a different association {moved:,}")
    if moved > 0.005 * np.unique(keys[np.repeat(acc_run, sizes)]).size:
        log("WARNING: the run's prior was not self-consistent (> 0.5% of matched entries would move). "
            "Re-run LyRA (Stage 4) so it uses the new table.")
    for k in (2, 3, 4, 5, 6):
        m = c_n[est] == k
        if m.any():
            q = np.percentile(np.exp(logf[est][m]), [10, 50, 90])
            log(f"  n={k}: {m.sum():4d} sets estimated, f p10/p50/p90 = {q[0]:.3f}/{q[1]:.3f}/{q[2]:.3f}")
        r = c_n[rare] == k
        if r.any():
            log(f"  n={k}: {r.sum():5d} rare sets pooled: sum N {N_w[rare][r].sum():.1f}, "
                f"sum E {E_rare[r].sum():.0f} -> default f {default[int(k)]:.4g}")

    table = {"|".join(sorted((names[c] for c in combo_cats(ci)),
                             key=lambda s: int(''.join(ch for ch in s if ch.isdigit()) or 0))):
             float(np.exp(logf[ci])) for ci in est}
    out = {"created": date.today().isoformat(),
           "method": "Budavari & Szalay (2008) Sect. V.3 self-consistent prior; "
                     "f_S = sum(P_match of accepted associations with catalog set S) / "
                     "sum over pixels of min_i N_i(pixel); see estimate_prior_completeness.py",
           "source_run": out_dir, "min_count": MIN_COUNT, "f_min": F_MIN, "tol_dex": TOL_DEX,
           "default_method": "pooled: sum N_S / sum E_S over the sets with 1..min_count-1 accepted "
                             "associations, per number of catalogs",
           "converged": converged, "iterations": history,
           "default_by_n": {str(k): v for k, v in sorted(default.items())},
           "table": table}
    with open(TABLE_OUT, "w") as fh:
        json.dump(out, fh, indent=1)
    shutil.copy(TABLE_OUT, os.path.join(os.path.dirname(TABLE_OUT), f"prior_completeness_{date.today():%Y%m%d}.json"))
    pd.DataFrame({"catalogs": list(table.keys()), "n_catalogs": c_n[est],
                  "N_weighted": N_w[est], "N_accepted": N_h[est],
                  "E_slots": [expected_slots(c) for c in est], "f": np.exp(logf[est])}
                 ).sort_values("N_accepted", ascending=False).to_csv(CSV_OUT, index=False)
    log(f"wrote {TABLE_OUT} ({len(table):,} catalog sets) and {CSV_OUT}")


if __name__ == "__main__":
    main()
