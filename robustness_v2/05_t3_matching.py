"""T3: matching geography.

Original: published pairs (master_dataset matched_pair_id) -> pair distance distribution (centroid, km).
Re-matching uses the published propensity score (master_dataset `propensity`), the published caliper 0.2 x SD of
logit (computed here and checked against 0.1875) and the published greedy rule (1:1 nearest on logit, without
replacement, treated in random order, random_state = 42 as src/matching_day12.py), with an added geographic rule:
  (a) within district: controls only from the treated cell's district;
  (b) max pair distance D = 50 km and 100 km: among unused controls within the caliper AND within D km, the one
      with the smallest logit distance. Implemented with a KD-tree on (logit / caliper, x / D, y / D) under the
      Chebyshev metric (box candidates, then exact Euclidean distance check), k doubled until found or exhausted.
For each variant: match rate, sample lost, |SMD| on the 7 covariates, pair-distance quantiles, and the published
event study (cell + season FE, district clusters) on the new pairs: shock k = 0, smallest gap k = 3, k = 8, mean
k = 6..8, lead k = -1 and (extension) k = -3, joint lead test.
Writes data/t3_pairs_<variant>.parquet, results/tables/t3_matching.csv, t3_pair_distance.csv.
"""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from _rv2 import DATA, MASTER, TABLES, CID, EventStudy, log_env

log_env(__file__)
COV = ["elevation_m", "slope_deg", "twi_approx", "dist_to_drainage_m", "cropland_frac", "preflood_ndvi_level",
       "preflood_ndvi_trend"]
M = pd.read_parquet(MASTER)
C = pd.read_parquet(DATA / "cells.parquet")[[CID, "x", "y"]]  # centroids (EPSG:32642), 01b_cell_centroids.py
M = M.merge(C, on=CID, how="left")
assert M.x.notna().all()
p = M.propensity.clip(1e-6, 1 - 1e-6); M["logit"] = np.log(p / (1 - p))
cal = 0.2 * M.logit[M.propensity.notna()].std()
print(f"caliper {cal:.4f} (published 0.1875)")
S = pd.read_parquet(DATA / "season_panel_all.parquet")


def smd(df):
    t, c = df[df.treated_t3 == 1], df[df.treated_t3 == 0]
    return {f"smd_{v}": (t[v].mean() - c[v].mean()) / np.sqrt((t[v].var() + c[v].var()) / 2) for v in COV}


def pair_dist(df):
    t = df[df.treated_t3 == 1].set_index("pair"); c = df[df.treated_t3 == 0].set_index("pair").loc[t.index]
    return np.hypot(t.x - c.x, t.y - c.y) / 1000, (t.district.to_numpy() == c.district.to_numpy()).mean()


def greedy(cand_fn):
    """Published greedy order: treated shuffled with random_state 42; cand_fn(t_row) -> control positions sorted
    by preference (already filtered by caliper / geography)."""
    sub = M[M.propensity.notna()]
    tr = sub[sub.treated_t3 == 1].sample(frac=1, random_state=42)
    used = np.zeros(len(CTRL), bool); pairs = []
    for i, (tid, tl, tx, ty, td) in enumerate(zip(tr[CID], tr.logit, tr.x, tr.y, tr.district)):
        for j in cand_fn(tl, tx, ty, td):
            if not used[j]:
                used[j] = True; pairs.append((tid, CTRL[CID].iat[j])); break
    return pairs


CTRL = M[(M.propensity.notna()) & (M.treated_t3 == 0)].reset_index(drop=True)
cl, cx, cy, cd = CTRL.logit.to_numpy(), CTRL.x.to_numpy(), CTRL.y.to_numpy(), CTRL.district.to_numpy()
by_d = {d: np.flatnonzero(cd == d) for d in np.unique(cd)}
order_d = {d: ix[np.argsort(cl[ix])] for d, ix in by_d.items()}


def within_district(tl, tx, ty, td):
    ix = order_d.get(td)
    if ix is None:
        return []
    s = cl[ix]; pos = np.searchsorted(s, tl)
    lo, hi = np.searchsorted(s, tl - cal), np.searchsorted(s, tl + cal, side="right")
    cand = ix[lo:hi]
    return cand[np.argsort(np.abs(cl[cand] - tl), kind="stable")]


def make_dist(Dkm):
    Dm = Dkm * 1000
    tree = cKDTree(np.c_[cl / cal, cx / Dm, cy / Dm])

    def f(tl, tx, ty, td):
        k = 64
        while True:
            dd, ii = tree.query([tl / cal, tx / Dm, ty / Dm], k=min(k, len(cl)), p=np.inf, distance_upper_bound=1.0)
            ok = np.isfinite(dd); ii = ii[ok]
            ii = ii[np.hypot(cx[ii] - tx, cy[ii] - ty) <= Dm]
            if len(ii) or ok.sum() < min(k, len(cl)):
                return ii[np.argsort(np.abs(cl[ii] - tl), kind="stable")] if len(ii) else []
            k *= 4
    return f


rows, dists = [], []
orig = M[M.matched_pair_id.notna()].assign(pair=lambda d: d.matched_pair_id)
variants = {"published": None, "within_district": within_district, "max_50km": make_dist(50), "max_100km": make_dist(100)}
n_treated = int(M[M.propensity.notna()].treated_t3.sum())
for name, fn in variants.items():
    if fn is None:
        df = orig
    else:
        pp = greedy(fn)
        pr = pd.DataFrame(pp, columns=["t", "c"]).assign(pair=lambda d: np.arange(len(d)))
        df = pd.concat([M.set_index(CID).loc[pr.t].reset_index().assign(pair=pr.pair.to_numpy()),
                        M.set_index(CID).loc[pr.c].reset_index().assign(pair=pr.pair.to_numpy())])
        df[[CID, "pair", "treated_t3", "district"]].to_parquet(DATA / f"t3_pairs_{name}.parquet", index=False)
    dkm, same = pair_dist(df)
    dists.append(dkm.describe(percentiles=[.1, .25, .5, .75, .9]).rename(name))
    npairs = int((df.treated_t3 == 1).sum())
    sp = S[S[CID].isin(df[CID])]
    W = sp.pivot(index=CID, columns="event_time", values="ndvi_anom")
    W = W.loc[np.sort(df[CID].unique())]
    first = df.set_index(CID).loc[W.index]
    Dv = first.treated_t3.to_numpy(float); dist = first.district.astype(str).to_numpy()
    res = {"variant": name, "pairs": npairs, "match_rate": npairs / n_treated, "sample_lost_vs_published": 1 - npairs / 87447,
           "pair_km_median": float(dkm.median()), "same_district_share": float(same),
           **{k: v for k, v in smd(df).items()}}
    res["max_abs_smd"] = max(abs(v) for k, v in res.items() if k.startswith("smd_"))
    for ext in (False, True):
        cols = [k for k in W.columns if ext or k != -3]
        es = EventStudy(W[cols].to_numpy(), Dv, cols, -2)
        ix = {k: es.names.index(f"b_{k}") for k in es.ks}
        def comb(ks, w=None):
            R = np.zeros(len(es.names))
            for k in ks:
                R[ix[k]] = 1 / len(ks)
            return es.test(R, dist)
        if not ext:
            for lab, ks in (("k0", [0]), ("k3", [3]), ("k8", [8]), ("mean6_8", [6, 7, 8]), ("lead_m1", [-1])):
                t = comb(ks); res[lab] = t["estimate"]; res[f"{lab}_se"] = t["se"]; res[f"{lab}_p"] = t["p"]
        else:
            t = comb([-3]); res["lead_m3"] = t["estimate"]; res["lead_m3_p"] = t["p"]
            R = np.zeros((2, len(es.names))); R[0, ix[-3]] = 1; R[1, ix[-1]] = 1
            t = es.test(R, dist); res["joint_leads_F"] = t["F"]; res["joint_leads_p"] = t["p"]
    rows.append(res); print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in res.items()}, flush=True)
T = pd.DataFrame(rows); T.to_csv(TABLES / "t3_matching.csv", index=False)
pd.concat(dists, axis=1).to_csv(TABLES / "t3_pair_distance.csv")
pd.set_option("display.width", 250)
print(T.round(4).T.to_string()); print(pd.concat(dists, axis=1).round(1).to_string())
