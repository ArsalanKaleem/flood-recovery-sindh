"""T1: pre-trend diagnostics.

Panels: (P) published, 11 seasons, one lead k = -1 (ref k = -2); (E) extension, 12 seasons, leads k = -3 and
k = -1 (k = -3 = partial Rabi 2020-21, 01_extra_lead.py; labelled extension).
(a) full sample, cell + season FE: lead coefficients, joint test (F with G-1 df, district clusters) and wild
    cluster restricted bootstrap (district, Webb, 9,999) per lead;
(b) the same with cell + district x season FE;
(c) per district (>= 200 treated and >= 200 control matched cells) and per division (GADM level 2), cell + season
    FE within the subsample, SEs clustered by cell (published ESM used heteroskedasticity-robust SEs per district);
(d) plot of lead coefficients with 95 % intervals (full sample, both FE, both panels).
Power: minimum detectable lead at 5 % two-sided, 80 % power = 2.8 x SE, compared with the shock.
Writes results/tables/t1_*.csv and results/figures/t1_leads.png.
"""
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from _rv2 import DATA, FIGS, REPO, TABLES, CID, EventStudy, load_panel, log_env, wide

log_env(__file__)
P = load_panel()
E = pd.read_parquet(DATA / "extra_lead_km3.parquet")
cells = np.sort(P[CID].unique())
first = P.drop_duplicates(CID).set_index(CID).loc[cells]
D = first.treated_t3.to_numpy(float); dist = first.district.astype(str).to_numpy()
panels = {}
for y in ("ndvi_anom", "evi_anom"):
    W = wide(P, y, cells)
    panels[("P", y)] = (W.to_numpy(), list(W.columns))
    We = W.copy(); We[-3] = E.set_index(CID)[y].reindex(cells).to_numpy()
    We = We[sorted(We.columns)]
    panels[("E", y)] = (We.to_numpy(), list(We.columns))

# division (GADM level 2) for each district name used in the panel
g3 = gpd.read_file(REPO / "data/raw/gadm41_PAK.gpkg", layer="ADM_ADM_3", engine="pyogrio", ignore_geometry=True)
g3 = g3[g3.NAME_1 == "Sindh"][["NAME_2", "NAME_3"]]
div_of = dict(zip(g3.NAME_3, g3.NAME_2)); div_of.setdefault("Jacobabad", div_of.get("Jakobabad", "Larkana"))
division = np.array([div_of.get(d, "UNKNOWN") for d in dist])
print("divisions:", pd.Series(division).value_counts().to_dict())

rows, plot = [], []
for (pn, y), (Y, ets) in panels.items():
    leads = [k for k in ets if k < 0 and k != -2]
    for fe, grp in (("cell+season", None), ("cell+district x season", dist)):
        es = EventStudy(Y, D, ets, -2, fe_group=grp)
        idx = {k: es.names.index(f"b_{k}") for k in es.ks}
        shock = es.beta[idx[0]]
        for k in leads:
            R = np.zeros(len(es.names)); R[idx[k]] = 1
            t = es.test(R, dist); w = es.wcb(R, dist)
            rows.append({"panel": pn, "outcome": y, "fe": fe, "scope": "all", "test": f"lead k={k}", "estimate": t["estimate"],
                         "se": t["se"], "p_cluster": t["p"], "p_wcb": w["p_wcb"], "ci_wcb_lo": w["ci_wcb_lo"],
                         "ci_wcb_hi": w["ci_wcb_hi"], "mde_80": 2.8 * t["se"], "shock": shock, "n_cells": len(D)})
            plot.append({"panel": pn, "outcome": y, "fe": fe, "k": k, "b": t["estimate"], "lo": t["estimate"] - 1.96 * t["se"],
                         "hi": t["estimate"] + 1.96 * t["se"]})
        if len(leads) > 1:
            R = np.zeros((len(leads), len(es.names)))
            for i, k in enumerate(leads):
                R[i, idx[k]] = 1
            t = es.test(R, dist)
            rows.append({"panel": pn, "outcome": y, "fe": fe, "scope": "all", "test": "joint leads", "F": t["F"], "p_cluster": t["p"],
                         "q": t["q"], "shock": shock, "n_cells": len(D)})
        print(pn, y, fe, "done", flush=True)

# (c) per district / division, NDVI, both panels, cell + season FE, cell-clustered
for scope_name, labels in (("district", dist), ("division", division)):
    for lab in np.unique(labels):
        m = labels == lab
        nt, nc = int(D[m].sum()), int((1 - D[m]).sum())
        if nt < 200 or nc < 200:
            rows.append({"panel": "-", "outcome": "ndvi_anom", "scope": f"{scope_name}:{lab}", "test": "skipped",
                         "n_treated": nt, "n_control": nc}); continue
        for pn in ("P", "E"):
            Y, ets = panels[(pn, "ndvi_anom")]
            es = EventStudy(Y[m], D[m], ets, -2)
            idx = {k: es.names.index(f"b_{k}") for k in es.ks}
            leads = [k for k in ets if k < 0 and k != -2]
            cl = cells[m]
            for k in leads:
                R = np.zeros(len(es.names)); R[idx[k]] = 1
                t = es.test(R, cl)
                rows.append({"panel": pn, "outcome": "ndvi_anom", "fe": "cell+season", "scope": f"{scope_name}:{lab}",
                             "test": f"lead k={k}", "estimate": t["estimate"], "se": t["se"], "p_cluster": t["p"],
                             "shock": es.beta[idx[0]], "n_treated": nt, "n_control": nc})
            if len(leads) > 1:
                R = np.zeros((len(leads), len(es.names)))
                for i, k in enumerate(leads):
                    R[i, idx[k]] = 1
                t = es.test(R, cl)
                rows.append({"panel": pn, "outcome": "ndvi_anom", "fe": "cell+season", "scope": f"{scope_name}:{lab}",
                             "test": "joint leads", "F": t["F"], "p_cluster": t["p"], "q": t["q"], "n_treated": nt, "n_control": nc})
        print(scope_name, lab, flush=True)

T = pd.DataFrame(rows); T.to_csv(TABLES / "t1_pretrends.csv", index=False)
PL = pd.DataFrame(plot); PL.to_csv(TABLES / "t1_leads_plot_data.csv", index=False)
fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for ax, y in zip(axes, ("ndvi_anom", "evi_anom")):
    for j, (pn, fe) in enumerate([("P", "cell+season"), ("P", "cell+district x season"), ("E", "cell+season"),
                                  ("E", "cell+district x season")]):
        d = PL[(PL.outcome == y) & (PL.panel == pn) & (PL.fe == fe)]
        off = (j - 1.5) * 0.08
        ax.errorbar(d.k + off, d.b, yerr=[d.b - d.lo, d.hi - d.b], fmt="o", capsize=3,
                    label=f"{'published panel' if pn == 'P' else 'with k=-3 (extension)'}, {fe}")
    ax.axhline(0, color="k", lw=0.6); ax.set_title(y.split("_")[0].upper()); ax.set_xlabel("event time k (reference k = -2)")
    ax.set_xticks([-3, -1])
axes[0].set_ylabel("lead coefficient, 95 % CI (district clusters)"); axes[0].legend(fontsize=7)
fig.tight_layout(); fig.savefig(FIGS / "t1_leads.png", dpi=200)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
print(T.round(5).to_string(index=False))
