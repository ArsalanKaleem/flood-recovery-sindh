"""T6: further checks, published specification unless stated.

(a) Placebos.
    (a1) The published placebo ("fake shock in Kharif 2021, estimated on the two pre-flood seasons only") re-run: a
         two-season panel (k = -2, -1) with D x 1[k = -1]. Check numerically whether it is the same contrast as the
         event-study lead k = -1 (same point estimate; SE differs), i.e. not independent evidence.
    (a2) Extension placebo with three pre-flood seasons (k = -3, -2, -1; partial Rabi 2020-21 included): fake
         shock at k = -1 relative to k = -3 and k = -2.
    (a3) Pseudo-treated never-flooded cells: within the published control cells only, half of each district's
         controls are randomly labelled "treated" (200 draws, seeds 20221001 + d); event study on the controls; the
         distribution of pseudo k = 0 and mean k = 6..8 coefficients is compared with the published estimates.
(b) Leave-one-district-out (22 fits): k = 0, k = 8 and mean k = 6..8 (the published LOO reported the shock only).
(c) Dose-response by flood-duration tercile (published cut points among treated: 5.1 and 9.0 detections, i.e.
    terciles of treated flood_duration), each treated cell with its own matched control, estimated (i) with the
    published cell + season FE and (ii) within district (cell + district x season FE): k = 0, k = 8, mean k = 6..8.
Writes results/tables/t6_*.csv.
"""
import numpy as np
import pandas as pd

from _rv2 import DATA, MASTER, TABLES, CID, SEED, EventStudy, load_panel, log_env, wide

log_env(__file__)
P = load_panel(); cells = np.sort(P[CID].unique())
first = P.drop_duplicates(CID).set_index(CID).loc[cells]
D = first.treated_t3.to_numpy(float); dist = first.district.astype(str).to_numpy(); pair = first.matched_pair_id.to_numpy()
W = wide(P, "ndvi_anom", cells); ets = list(W.columns); Y = W.to_numpy()
E = pd.read_parquet(DATA / "extra_lead_km3.parquet").set_index(CID)["ndvi_anom"].reindex(cells).to_numpy()


def coefs(es, cl, targets=((0,), (8,), (6, 7, 8))):
    ix = {k: es.names.index(f"b_{k}") for k in es.ks}; out = {}
    for ks in targets:
        R = np.zeros(len(es.names))
        for k in ks:
            R[ix[k]] = 1 / len(ks)
        t = es.test(R, cl); lab = f"k{ks[0]}" if len(ks) == 1 else "mean6_8"
        out[lab] = t["estimate"]; out[f"{lab}_se"] = t["se"]; out[f"{lab}_p"] = t["p"]
    return out


# (a1)
i2, i1 = ets.index(-2), ets.index(-1)
es2 = EventStudy(Y[:, [i2, i1]], D, [-2, -1], -2)
t2 = es2.test(np.array([1.0]), dist)
esf = EventStudy(Y, D, ets, -2); lead = esf.test(np.eye(len(esf.names))[esf.names.index("b_-1")], dist)
pl = [{"check": "(a1) published placebo re-run (2 seasons)", "estimate": t2["estimate"], "se": t2["se"], "p": t2["p"]},
      {"check": "(a1) event-study lead k=-1 (11 seasons)", "estimate": lead["estimate"], "se": lead["se"], "p": lead["p"]},
      {"check": "(a1) identical point estimate?", "estimate": float(abs(t2["estimate"] - lead["estimate"]) < 1e-10)}]
# (a2)
Y3 = np.c_[E, Y[:, i2], Y[:, i1]]
for ref in (-3, -2):
    es3 = EventStudy(Y3, D, [-3, -2, -1], ref)
    R = np.zeros(len(es3.names)); R[es3.names.index("b_-1")] = 1
    t3 = es3.test(R, dist)
    pl.append({"check": f"(a2) fake shock k=-1, 3 pre seasons, ref k={ref}", "estimate": t3["estimate"], "se": t3["se"], "p": t3["p"]})
# (a3)
ctrl = D == 0; Yc = Y[ctrl]; dc = dist[ctrl]; draws = []
for d in range(200):
    rng = np.random.default_rng(SEED + d)
    pseudo = np.zeros(ctrl.sum())
    for g in np.unique(dc):
        ix = np.flatnonzero(dc == g); pseudo[rng.choice(ix, len(ix) // 2, replace=False)] = 1
    es = EventStudy(Yc, pseudo, ets, -2)
    b = dict(zip(es.names, es.beta))
    draws.append({"draw": d, "k0": b["b_0"], "k8": b["b_8"], "mean6_8": (b["b_6"] + b["b_7"] + b["b_8"]) / 3})
DR = pd.DataFrame(draws); DR.to_csv(TABLES / "t6_pseudo_treated_draws.csv", index=False)
for c in ("k0", "k8", "mean6_8"):
    pl.append({"check": f"(a3) pseudo-treated controls, {c}: mean [2.5 %, 97.5 %] over 200 draws", "estimate": DR[c].mean(),
               "lo": DR[c].quantile(.025), "hi": DR[c].quantile(.975), "max_abs": DR[c].abs().max()})
PL = pd.DataFrame(pl); PL.to_csv(TABLES / "t6_placebo.csv", index=False); print(PL.round(5).to_string(index=False), flush=True)

# (b) LOO
loo = []
for g in np.unique(dist):
    m = dist != g
    es = EventStudy(Y[m], D[m], ets, -2)
    loo.append({"dropped": g, "n_cells": int(m.sum()), **coefs(es, dist[m])})
LOO = pd.DataFrame(loo); LOO.to_csv(TABLES / "t6_loo.csv", index=False)
print(LOO.round(4).to_string(index=False))
print("LOO ranges:", {c: (round(LOO[c].min(), 4), round(LOO[c].max(), 4)) for c in ("k0", "k8", "mean6_8")}, flush=True)

# (c) dose terciles
M = pd.read_parquet(MASTER, columns=[CID, "flood_duration", "matched_pair_id", "treated_t3"]).set_index(CID)
fd_t = M[(M.treated_t3 == 1) & M.matched_pair_id.notna()].set_index("matched_pair_id").flood_duration
cuts = np.quantile(fd_t, [1 / 3, 2 / 3])
terc_pair = 1 + (fd_t > cuts[0]).astype(int) + (fd_t > cuts[1]).astype(int)
terc = pd.Series(pair).map(terc_pair).to_numpy()
rows = []
for fe, grp in (("cell+season", None), ("cell+district x season", "dist")):
    for q in (1, 2, 3):
        m = terc == q
        es = EventStudy(Y[m], D[m], ets, -2, fe_group=dist[m] if grp else None)
        rows.append({"fe": fe, "tercile": q, "cut_points": f"{cuts[0]:.2f}, {cuts[1]:.2f}", "pairs": int(m.sum() // 2),
                     **coefs(es, dist[m])})
DS = pd.DataFrame(rows); DS.to_csv(TABLES / "t6_dose_terciles.csv", index=False); print(DS.round(4).to_string(index=False))
