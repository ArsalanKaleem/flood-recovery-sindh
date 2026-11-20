"""T2 (a, b) and the inputs for T2 (c) HonestDiD.

(a) unadjusted published coefficients.
(b) adjustments for a non-parallel pre-period path, each a linear combination of event-study coefficients (delta-method
    SEs, district clusters, published convention):
    b1 linear trend through the reference (k = -2, 0) and the published lead (k = -1): adj_k = b_k - b_-1 (k + 2);
    b2 least-squares linear trend through k = -3 (extension), -2, -1: line a + s k fitted to (b_-3, 0, b_-1),
       adj_k = b_k - (a + s k);
    b3 seasonal offset, no trend: k = -1 is Rabi and k = -2 is Kharif, and the published Table 4 shows treated cells
       had a different seasonal profile before the flood, so a "lead" may be a season-type offset. Rabi effects
       (odd k) are re-referenced to pre-flood Rabi: adj_k = b_k - b_-1; Kharif effects unchanged.
    BIAS DIRECTION (checked against the signs, printed): if b_-1 > 0 (flooded cells greener than controls relative to
    the reference before the flood), every adjustment SUBTRACTS a positive amount from post-flood coefficients, so the
    adjusted gaps are LARGER in magnitude (more negative), not smaller. If b_-1 < 0, the reverse.
Both FE versions (cell + season = published; cell + district x season), NDVI (and EVI for (a)/(b1)).
(c) inputs: coefficients and full district-clustered covariance re-estimated with reference k = -1 (HonestDiD needs the
    reference just before treatment), published panel (pre: k = -2) and extension (pre: k = -3, -2), both FE.
Writes results/tables/t2_trend_adjusted.csv and data/honestdid_inputs/*.csv.
"""
import numpy as np
import pandas as pd

from _rv2 import DATA, TABLES, CID, EventStudy, load_panel, log_env, wide

log_env(__file__)
P = load_panel(); E = pd.read_parquet(DATA / "extra_lead_km3.parquet")
cells = np.sort(P[CID].unique()); first = P.drop_duplicates(CID).set_index(CID).loc[cells]
D = first.treated_t3.to_numpy(float); dist = first.district.astype(str).to_numpy()
OUT = DATA / "honestdid_inputs"; OUT.mkdir(exist_ok=True)


def panel(y, ext):
    W = wide(P, y, cells)
    if ext:
        W[-3] = E.set_index(CID)[y].reindex(cells).to_numpy(); W = W[sorted(W.columns)]
    return W.to_numpy(), list(W.columns)


rows = []
POST = list(range(0, 9))
for y in ("ndvi_anom", "evi_anom"):
    for fe, grp in (("cell+season", None), ("cell+district x season", dist)):
        Y, ets = panel(y, True)
        es = EventStudy(Y, D, ets, -2, fe_group=grp)
        n = len(es.names); ix = {k: es.names.index(f"b_{k}") for k in es.ks}
        bm1, bm3 = es.beta[ix[-1]], es.beta[ix[-3]]
        a_ls = (bm3 + 0 + bm1) / 3 + 0.0; s_ls = (bm1 - bm3) / 2      # LS line over k = -3, -2, -1 (centre -2)
        a_ls = a_ls - s_ls * (-2)                                       # intercept at k = 0 of line through centre
        print(f"{y} {fe}: b_-1 = {bm1:+.4f}, b_-3 = {bm3:+.4f}; LS slope {s_ls:+.4f}/season "
              f"-> adjustments make post gaps {'MORE negative' if bm1 > 0 else 'less negative'} (b1)", flush=True)

        def vec(method, k):
            R = np.zeros(n); R[ix[k]] = 1.0
            if method == "b1":
                R[ix[-1]] -= (k + 2)
            elif method == "b2":                                       # a + s k with a, s linear in (b_-3, b_-1)
                # line through points (-3, b_-3), (-2, 0), (-1, b_-1): mean = (b_-3 + b_-1)/3 at k = -2, slope (b_-1 - b_-3)/2
                R[ix[-3]] -= (1 / 3 - (k + 2) / 2); R[ix[-1]] -= (1 / 3 + (k + 2) / 2)
            elif method == "b3" and k % 2 == 1:
                R[ix[-1]] -= 1.0
            return R

        for method in ("a", "b1", "b2", "b3"):
            for k in POST:
                t = es.test(vec(method, k), dist)
                rows.append({"outcome": y, "fe": fe, "method": method, "k": k, "estimate": t["estimate"], "se": t["se"], "p": t["p"]})
            Rm = sum(vec(method, k) for k in (6, 7, 8)) / 3
            t = es.test(Rm, dist)
            rows.append({"outcome": y, "fe": fe, "method": method, "k": "mean6-8", "estimate": t["estimate"], "se": t["se"], "p": t["p"]})
        # HonestDiD inputs: reference k = -1
        for ext in (False, True):
            Y2, ets2 = panel(y, ext)
            es2 = EventStudy(Y2, D, ets2, -1, fe_group=grp)
            V, G = es2.vcov(dist)
            tag = f"{y.split('_')[0]}_{'ext' if ext else 'pub'}_{'twfe' if grp is None else 'dsfe'}"
            pd.DataFrame({"name": es2.names, "beta": es2.beta}).to_csv(OUT / f"beta_{tag}.csv", index=False)
            pd.DataFrame(V, index=es2.names, columns=es2.names).to_csv(OUT / f"vcov_{tag}.csv")
T = pd.DataFrame(rows); T.to_csv(TABLES / "t2_trend_adjusted.csv", index=False)
pd.set_option("display.width", 200); pd.set_option("display.max_rows", 300)
print(T[T.k.isin([0, 3, 8, "mean6-8"])].round(4).to_string(index=False))
