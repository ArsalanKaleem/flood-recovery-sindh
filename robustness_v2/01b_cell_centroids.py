"""Cell centroids (EPSG:32642) from data/processed/analysis_grid.gpkg, so robustness_v2 does not depend on paper_b.
Writes data/cells.parquet (cell_id, district, x, y)."""
import geopandas as gpd
import pandas as pd

from _rv2 import DATA, REPO, CID, hash_inputs, log_env

log_env(__file__)
src = REPO / "data/processed/analysis_grid.gpkg"
hash_inputs([src], "cell_centroids")
g = gpd.read_file(src, engine="pyogrio")
c = g.geometry.centroid
pd.DataFrame({CID: g[CID].to_numpy(), "district": g.district.to_numpy(), "x": c.x.to_numpy(), "y": c.y.to_numpy()}).to_parquet(
    DATA / "cells.parquet", index=False)
print(len(g), g.crs)
