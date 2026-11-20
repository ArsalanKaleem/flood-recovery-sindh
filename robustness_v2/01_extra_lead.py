"""Labelled EXTENSION (decision log rule 6): a second pre-period lead k = -3 from the partial Rabi 2020-21 season.

Source (read only): C:/Projects/flood-recovery-sindh/data/processed/trajectories/trajectory_*.parquet (monthly
ndvi_anom / evi_anom per cell; the series starts 2021-01, so Rabi 2020-21 has Jan-Apr 2021 = 4 of 6 months).
Season value = mean of available months (as src/did_day13.py), then clipped at the published panel's winsorisation
bounds (the min / max of did_panel ndvi_anom and evi_anom), so k = -3 is on the same scale.
Validation: Kharif 2021 (k = -2) and Rabi 2021-22 (k = -1) recomputed the same way must match did_panel
(before any clipping difference) for matched cells.
Writes data/extra_lead_km3.parquet (cell_id, ndvi_anom, evi_anom, n_months) and results/tables/t1_extra_lead_validation.csv.
"""
import numpy as np
import pandas as pd

from _rv2 import ORIG, DATA, TABLES, CID, hash_inputs, load_panel, log_env

log_env(__file__)
files = sorted((ORIG / "data/processed/trajectories").glob("trajectory_*.parquet"))
hash_inputs(files, "extra_lead_trajectories")
P = load_panel()
cells = set(P[CID].unique())
lo = {y: P[y].min() for y in ("ndvi_anom", "evi_anom")}; hi = {y: P[y].max() for y in ("ndvi_anom", "evi_anom")}
parts = []
for f in files:
    d = pd.read_parquet(f, columns=[CID, "month", "ndvi_anom", "evi_anom"])
    d = d[d[CID].isin(cells)]
    m = pd.PeriodIndex(d["month"], freq="M")
    d = d.assign(y=m.year, mo=m.month)
    d["season"] = np.select([(d.y == 2021) & (d.mo <= 4), (d.y == 2021) & d.mo.between(5, 10),
                             ((d.y == 2021) & (d.mo >= 11)) | ((d.y == 2022) & (d.mo <= 4))],
                            ["Rabi_2020-21", "Kharif_2021", "Rabi_2021-22"], "other")
    d = d[d.season != "other"]
    parts.append(d.groupby([CID, "season"]).agg(ndvi_anom=("ndvi_anom", "mean"), evi_anom=("evi_anom", "mean"),
                                                n_months=("ndvi_anom", "count")).reset_index())
    print(f.name, len(d), flush=True)
S = pd.concat(parts)
val = []
for s, k in (("Kharif_2021", -2), ("Rabi_2021-22", -1)):
    a = S[S.season == s].set_index(CID)
    b = P[P.event_time == k].set_index(CID)
    for y in ("ndvi_anom", "evi_anom"):
        x = a[y].clip(lo[y], hi[y]).reindex(b.index)
        val.append({"season": s, "var": y, "n_cells": int(x.notna().sum()), "max_abs_diff": float((x - b[y]).abs().max()),
                    "share_within_1e-6": float(((x - b[y]).abs() <= 1e-6).mean())})
V = pd.DataFrame(val); V.to_csv(TABLES / "t1_extra_lead_validation.csv", index=False); print(V.to_string(index=False))
E = S[S.season == "Rabi_2020-21"].copy()
for y in ("ndvi_anom", "evi_anom"):
    E[y] = E[y].clip(lo[y], hi[y])
E = E[[CID, "ndvi_anom", "evi_anom", "n_months"]]
E.to_parquet(DATA / "extra_lead_km3.parquet", index=False)
print(f"k=-3 cells {len(E):,} of {len(cells):,}; months per cell: {E.n_months.value_counts().to_dict()}")
