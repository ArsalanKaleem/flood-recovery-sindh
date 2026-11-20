"""T5: inference with 22 clusters, published specification (NDVI and EVI).

For k = 0, 3, 8 and mean k = 6..8 (and the lead k = -1): district-clustered SE (published convention), wild cluster
restricted bootstrap by district (Webb 6-point weights, B = 9,999, seed 20221001; p-value and percentile-t 95 %
interval), and finer clustering by taluka = OSM admin_level 7 polygons (Geofabrik Pakistan extract 2026-07-12,
gis_osm_adminareas_a_free_1.shp, path from env GEOFABRIK_DIR; GADM 4.1 has no taluka level). Cells outside every
taluka polygon go to the nearest one within 2 km, else form singleton clusters (count reported).
Writes data/cell_taluka.parquet, results/tables/t5_inference.csv.
"""
import os

import geopandas as gpd
import numpy as np
import pandas as pd

from _rv2 import DATA, TABLES, CID, CORE, EventStudy, load_panel, log_env, wide

log_env(__file__)
GDIR = os.environ.get("GEOFABRIK_DIR", r"C:\Users\Abbasi\Desktop\pakistan-260712-free.shp")
P = load_panel(); cells = np.sort(P[CID].unique())
first = P.drop_duplicates(CID).set_index(CID).loc[cells]
D = first.treated_t3.to_numpy(float); dist = first.district.astype(str).to_numpy()
tp = DATA / "cell_taluka.parquet"
if not tp.exists():
    a = gpd.read_file(os.path.join(GDIR, "gis_osm_adminareas_a_free_1.shp"), engine="pyogrio")
    s = gpd.read_file(CORE / "RHAI/data/sindh_boundary.gpkg").to_crs(4326).union_all()
    t = a[(a.fclass == "admin_level7") & a.representative_point().within(s)].to_crs(32642)
    c = pd.read_parquet(DATA / "cells.parquet").set_index(CID).loc[cells]
    pts = gpd.GeoDataFrame({CID: cells}, geometry=gpd.points_from_xy(c.x, c.y), crs=32642)
    j = gpd.sjoin(pts, t[["osm_id", "geometry"]], how="left", predicate="within")
    j = j[~j.index.duplicated()]
    miss = j.osm_id.isna()
    nn = gpd.sjoin_nearest(pts[miss], t[["osm_id", "geometry"]], how="left", max_distance=2000)
    nn = nn[~nn.index.duplicated()]
    j.loc[miss, "osm_id"] = nn.osm_id
    tk = j.osm_id.to_numpy(dtype=object)
    miss2 = pd.isna(tk)                                  # pandas 3: astype(str) keeps missing values missing
    tk = np.where(miss2, np.char.add("single_", cells.astype(str)), tk.astype(str))
    out = pd.DataFrame({CID: cells, "taluka": tk.astype(str)})
    out.to_parquet(tp, index=False)
tal = pd.read_parquet(tp).set_index(CID).loc[cells, "taluka"].to_numpy()
print(f"talukas: {len(np.unique(tal))} clusters; singletons {int(pd.Series(tal).str.startswith('single_').sum())}")
rows = []
for y in ("ndvi_anom", "evi_anom"):
    W = wide(P, y, cells); es = EventStudy(W.to_numpy(), D, list(W.columns), -2)
    ix = {k: es.names.index(f"b_{k}") for k in es.ks}
    for lab, ks in (("k=0", [0]), ("k=3", [3]), ("k=8", [8]), ("mean k=6..8", [6, 7, 8]), ("lead k=-1", [-1])):
        R = np.zeros(len(es.names))
        for k in ks:
            R[ix[k]] = 1 / len(ks)
        td = es.test(R, dist); tt = es.test(R, tal); w = es.wcb(R, dist)
        rows.append({"outcome": y, "target": lab, "estimate": td["estimate"], "se_district": td["se"], "p_district": td["p"],
                     "ci_district_lo": td["estimate"] - 1.96 * td["se"], "ci_district_hi": td["estimate"] + 1.96 * td["se"],
                     "p_wcb_district": w["p_wcb"], "ci_wcb_lo": w["ci_wcb_lo"], "ci_wcb_hi": w["ci_wcb_hi"],
                     "se_taluka": tt["se"], "p_taluka": tt["p"], "G_taluka": tt["G"]})
        print(rows[-1], flush=True)
T = pd.DataFrame(rows); T.to_csv(TABLES / "t5_inference.csv", index=False)
pd.set_option("display.width", 250); print(T.round(4).to_string(index=False))
