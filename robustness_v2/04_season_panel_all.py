"""Season-mean NDVI / EVI anomalies for ALL cropland cells (needed by T3 re-matching and T6 placebos).

Source (read only): C:/Projects/flood-recovery-sindh/data/processed/trajectories/trajectory_*.parquet.
Seasons as src/did_day13.py (Kharif May-Oct, Rabi Nov-Apr labelled by start year), event time relative to Kharif
2022, Rabi 2020-21 kept as k = -3 (partial: Jan-Apr 2021). Values clipped at the published panel's winsorisation
bounds (did_panel min / max), so re-matched samples are on the published scale. Seasons with no valid month stay
missing. Validation: for matched cells, k = -2 ... 8 equal did_panel (checked here on all seasons).
Writes data/season_panel_all.parquet (cell_id, event_time, ndvi_anom, evi_anom, n_months).
"""
import numpy as np
import pandas as pd

from _rv2 import ORIG, DATA, TABLES, CID, load_panel, log_env

log_env(__file__)
P = load_panel()
lo = {y: P[y].min() for y in ("ndvi_anom", "evi_anom")}; hi = {y: P[y].max() for y in ("ndvi_anom", "evi_anom")}
parts = []
for f in sorted((ORIG / "data/processed/trajectories").glob("trajectory_*.parquet")):
    d = pd.read_parquet(f, columns=[CID, "month", "ndvi_anom", "evi_anom"])
    m = pd.PeriodIndex(d["month"], freq="M"); yr, mo = m.year.to_numpy(), m.month.to_numpy()
    kh = (mo >= 5) & (mo <= 10)
    start = np.where(kh, yr, np.where(mo >= 11, yr, yr - 1))
    # event time: Kharif y -> 2*(y-2022); Rabi starting y -> 2*(y-2022)+1
    d["event_time"] = np.where(kh, 2 * (start - 2022), 2 * (start - 2022) + 1)
    d = d[d.event_time.between(-3, 8)]
    parts.append(d.groupby([CID, "event_time"]).agg(ndvi_anom=("ndvi_anom", "mean"), evi_anom=("evi_anom", "mean"),
                                                    n_months=("ndvi_anom", "count")).reset_index())
    print(f.name, flush=True)
S = pd.concat(parts, ignore_index=True)
for y in ("ndvi_anom", "evi_anom"):
    S[y] = S[y].clip(lo[y], hi[y])
S.to_parquet(DATA / "season_panel_all.parquet", index=False)
chk = P.merge(S, on=[CID, "event_time"], suffixes=("", "_all"))
v = {y: float((chk[y] - chk[f"{y}_all"]).abs().max()) for y in ("ndvi_anom", "evi_anom")}
pd.DataFrame([{"rows_matched_panel": len(P), "rows_joined": len(chk), **{f"max_abs_diff_{k}": x for k, x in v.items()}}]).to_csv(
    TABLES / "t3_season_panel_validation.csv", index=False)
print(f"cells {S[CID].nunique():,}; rows {len(S):,}; joined {len(chk):,}/{len(P):,}; max diffs {v}")
print("seasons per cell:", S.groupby(CID).size().value_counts().sort_index().to_dict())
