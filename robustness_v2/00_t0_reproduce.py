"""T0: reproduce the published event study from the saved matched panel.

Reference: results/tables/day13_eventstudy_{ndvi,evi}.csv (src/did_day13.py; PanelOLS, cell + season effects,
district-clustered SEs, reference k = -2). Two independent routes: (1) linearmodels PanelOLS exactly as
did_day13.py; (2) the demeaned-OLS estimator in _rv2.py used by every later variant.
Tolerance: coefficients within 1e-4 of the published table and SEs within 1 % (route 1), and route 2 equal to
route 1 within 1e-8 (coefficients) and SEs within 0.5 % (rv2 uses CR1 x G/(G-1), the linearmodels
convention up to a residual degrees-of-freedom difference of about 0.1 %).
Headline values checked against the prompt: shock k = 0 about -0.20; smallest gap k = 3 about -0.06;
widening again from k = 4; k = 8 about -0.11.
Writes results/tables/t0_reproduction.csv.
"""
import numpy as np
import pandas as pd
from linearmodels.panel import PanelOLS

from _rv2 import PANEL, MASTER, REPO, TABLES, CID, EventStudy, hash_inputs, load_panel, log_env, wide

log_env(__file__)
hash_inputs([PANEL, MASTER, REPO / "results/tables/day13_eventstudy_ndvi.csv",
             REPO / "results/tables/day13_eventstudy_evi.csv"], "t0")
P = load_panel()
rows = []
for y in ("ndvi_anom", "evi_anom"):
    tag = y.split("_")[0]
    pub = pd.read_csv(REPO / f"results/tables/day13_eventstudy_{tag}.csv").set_index("event_time")
    df = P.copy()
    ks = sorted(k for k in df.event_time.unique() if k != -2)
    nm = lambda k: f"et_m{abs(k)}" if k < 0 else f"et_p{k}"
    for k in ks:
        df[nm(k)] = ((df.treated_t3 == 1) & (df.event_time == k)).astype(int)
    d = df.assign(ci=df[CID].astype(str)).set_index(["ci", "event_time"])
    r1 = PanelOLS(d[y], d[[nm(k) for k in ks]], entity_effects=True, time_effects=True).fit(
        cov_type="clustered", clusters=d["district"])
    W = wide(P, y); cells = W.index
    first = P.drop_duplicates(CID).set_index(CID).loc[cells]
    es = EventStudy(W.to_numpy(), first.treated_t3.to_numpy(float), list(W.columns), -2)
    V, G = es.vcov(first.district.to_numpy())
    for i, k in enumerate(ks):
        rows.append({"outcome": tag, "event_time": k, "coef_pub": pub.loc[k, "coef"], "se_pub": pub.loc[k, "se"],
                     "coef_panelols": r1.params[nm(k)], "se_panelols": r1.std_errors[nm(k)],
                     "coef_rv2": es.beta[i], "se_rv2": np.sqrt(V[i, i])})
R = pd.DataFrame(rows)
R["d_coef_pub"] = (R.coef_panelols - R.coef_pub).abs(); R["d_se_pub_rel"] = (R.se_panelols / R.se_pub - 1).abs()
R["d_coef_rv2"] = (R.coef_rv2 - R.coef_panelols).abs(); R["se_ratio_rv2"] = R.se_rv2 / R.se_panelols
R["pass"] = (R.d_coef_pub <= 1e-4) & (R.d_se_pub_rel <= 0.01) & (R.d_coef_rv2 <= 1e-8) & ((R.se_ratio_rv2 - 1).abs() <= 5e-3)
R.to_csv(TABLES / "t0_reproduction.csv", index=False)
pd.set_option("display.width", 220)
print(R.round(6).to_string(index=False))
n = R[R.outcome == "ndvi"].set_index("event_time").coef_panelols
print(f"headline NDVI: shock {n[0]:.4f}; k3 {n[3]:.4f}; k4 {n[4]:.4f}; k8 {n[8]:.4f}; mean k6-8 {n[[6,7,8]].mean():.4f}")
print(f"rv2 / PanelOLS SE ratio range {R.se_ratio_rv2.min():.4f} to {R.se_ratio_rv2.max():.4f}")
print("T0 ACCEPTANCE:", "PASS" if R["pass"].all() else "FAIL")
