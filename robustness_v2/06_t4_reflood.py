"""T4: re-flooding in 2025.

Mask: Paper A Sentinel-1 rasters (read only), core-data/paper_a/data/raw/s1_flood/s1_flood_2025_30m.tif (v1: bands
detections / flood_days / obs_days) and the dry-season persistence correction (v2, Paper A decision 2026-10-20:
a pixel observed on >= 5 dry-season dates and flagged on >= 50 % of them is treated as masked) from
s1_dry_2025_30m.tif (band 1 flagged count, band 2 observations). Same VV < -17 dB method as the 2022 treatment, but a
different processing chain than the base flood_duration export. LIMITATION: low precision near the desert margin
(Paper A: Dynamic World agreement kappa 0.39; false detections in Khairpur, Sukkur, Ghotki); v2 reduces but does
not remove them.
Cell flag (Paper B definition, reproduced exactly): share of observed 30 m pixels with detections >= 3 is >= 0.5
(each 300 m cell = an exact 10 x 10 pixel block). Sensitivity flag: share >= 0.1.
The "about 15 %" figure (Paper B): 1 - b_P(excluding pairs with either member flagged) / b_P(all), b_P = mean of
k = 6..8 under the published specification.
Variants (published spec otherwise): (a) exclude flagged pairs (v1, v2; >= 0.5 and >= 0.1);
(b) time-varying control: flag x 1[k = 6], flag x 1[k = 7], flag x 1[k = 8] (2025 monsoon onward), and the
    continuous share instead of the flag;
(c) truncate before the 2025 monsoon: drop k >= 6; persistent gap read at k = 4, 5 and mean k = 4..5.
Writes data/t4_flags.parquet, results/tables/t4_reflood.csv.
"""
import numpy as np
import pandas as pd
import rasterio

from _rv2 import CORE, DATA, TABLES, CID, EventStudy, load_panel, log_env, wide

log_env(__file__)
A = CORE / "paper_a/data/raw/s1_flood"
P = load_panel(); cells = np.sort(P[CID].unique())
first = P.drop_duplicates(CID).set_index(CID).loc[cells]
D = first.treated_t3.to_numpy(float); dist = first.district.astype(str).to_numpy()
pair = first.matched_pair_id.to_numpy()
cxy = pd.read_parquet(DATA / "cells.parquet").set_index(CID).loc[cells]

with rasterio.open(A / "s1_flood_2025_30m.tif") as r:
    det, obs = r.read(1), r.read(3); left, top = r.transform.c, r.transform.f
with rasterio.open(A / "s1_dry_2025_30m.tif") as r2:
    dfd, dob = r2.read(1).astype(np.float32), r2.read(2).astype(np.float32)
persistent = (dob >= 5) & (dfd >= 0.5 * np.maximum(dob, 1))
c0 = np.rint((cxy.x.to_numpy() - 150 - left) / 30).astype(int); r0 = np.rint((top - (cxy.y.to_numpy() + 150)) / 30).astype(int)
blk = np.add.outer(np.arange(10), np.zeros(10, int))
rows_ = r0[:, None, None] + blk[None]; cols_ = c0[:, None, None] + blk.T[None]
d_, o_, ps_ = det[rows_, cols_], obs[rows_, cols_] > 0, persistent[rows_, cols_]
F = pd.DataFrame({CID: cells})
for mask, ok in (("v1", o_), ("v2", o_ & ~ps_)):
    n = ok.sum((1, 2))
    F[f"share_{mask}"] = np.where(n > 0, ((d_ >= 3) & ok).sum((1, 2)) / np.maximum(n, 1), 0.0)
F.to_parquet(DATA / "t4_flags.parquet", index=False)
del det, obs, dfd, dob, persistent

W = wide(P, "ndvi_anom", cells); ets = list(W.columns); Y = W.to_numpy()
rows = []


def summarise(es, label, extra=None, n_pairs=None, ks_report=((0,), (3,), (8,), (6, 7, 8), (-1,)), cl=None):
    ix = {k: es.names.index(f"b_{k}") for k in es.ks}
    r = {"variant": label, "n_pairs": n_pairs, **(extra or {})}
    for ks in ks_report:
        if not all(k in ix for k in ks):
            continue
        R = np.zeros(len(es.names))
        for k in ks:
            R[ix[k]] = 1 / len(ks)
        t = es.test(R, cl)
        lab = "k" + "_".join(map(str, ks)) if len(ks) == 1 else f"mean{ks[0]}_{ks[-1]}"
        r[lab] = t["estimate"]; r[f"{lab}_se"] = t["se"]; r[f"{lab}_p"] = t["p"]
    rows.append(r); print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    return r


base = summarise(EventStudy(Y, D, ets, -2), "published", n_pairs=87447, cl=dist)
for mask in ("v1", "v2"):
    sh = F[f"share_{mask}"].to_numpy()
    for thr in (0.5, 0.1):
        flag = sh >= thr
        pf = pd.Series(flag, index=pair).groupby(level=0).any()
        keep = ~pd.Series(pair).map(pf).to_numpy()
        extra = {"mask": mask, "threshold": thr, "flag_share_treated": flag[D == 1].mean(), "flag_share_control": flag[D == 0].mean(),
                 "pairs_excluded_share": float(pf.mean())}
        r = summarise(EventStudy(Y[keep], D[keep], ets, -2), f"(a) exclude flagged pairs", extra, int(keep.sum() // 2), cl=dist[keep])
        r["share_of_persistent_gap_linked"] = 1 - r["mean6_8"] / base["mean6_8"]
        fx = {f"flag_k{k}": np.outer(flag.astype(float), np.array(ets) == k) for k in (6, 7, 8)}
        summarise(EventStudy(Y, D, ets, -2, extra=fx), "(b) flag x season control", extra, 87447, cl=dist)
        if thr == 0.5:
            sx = {f"share_k{k}": np.outer(sh, np.array(ets) == k) for k in (6, 7, 8)}
            summarise(EventStudy(Y, D, ets, -2, extra=sx), "(b) share x season control", {"mask": mask}, 87447, cl=dist)
keep_k = [k for k in ets if k < 6]
summarise(EventStudy(Y[:, [ets.index(k) for k in keep_k]], D, keep_k, -2), "(c) truncate before 2025 monsoon (k <= 5)",
          n_pairs=87447, ks_report=((0,), (3,), (4,), (5,), (4, 5), (-1,)), cl=dist)
by_d = pd.DataFrame({"district": dist, "D": D, "v1": F.share_v1.to_numpy() >= .5, "v2": F.share_v2.to_numpy() >= .5}).groupby(["district", "D"])[["v1", "v2"]].mean().unstack()
by_d.to_csv(TABLES / "t4_flag_share_by_district.csv")
T = pd.DataFrame(rows); T.to_csv(TABLES / "t4_reflood.csv", index=False)
pd.set_option("display.width", 250); print(T.round(4).to_string(index=False)); print(by_d.round(3).to_string())
