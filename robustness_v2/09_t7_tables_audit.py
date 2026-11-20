"""T7: supplement-ready tables, the variant forest plot and the audit of every number cited in the robustness_v2
documents (docs/robustness_v2_summary.md, docs/published_claims.md verdicts, docs/paper_b_disclosure.md,
docs/editor_message_draft.md). Reads only results/tables/*.csv written by scripts 00-08; recomputes nothing.
Prints KEY = value lines and writes results/robustness_v2_numbers.json / .txt and results/tables/S*_*.csv.
"""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from _rv2 import FIGS, RV2, TABLES, log_env

log_env(__file__)
t = lambda n: pd.read_csv(TABLES / n)
N = {}

# ---- T0 -----------------------------------------------------------------------------------------------
t0 = t("t0_reproduction.csv"); n0 = t0[t0.outcome == "ndvi"].set_index("event_time")
N["t0.pass"] = bool(t0["pass"].all()); N["t0.max_coef_diff"] = float(t0.d_coef_pub.max())
for k in (-1, 0, 3, 4, 8):
    N[f"pub.k{k}"] = float(n0.loc[k, "coef_pub"]); N[f"pub.k{k}_se"] = float(n0.loc[k, "se_pub"])
N["pub.mean6_8"] = float(n0.loc[[6, 7, 8], "coef_panelols"].mean())
# ---- T1 -----------------------------------------------------------------------------------------------
t1 = t("t1_pretrends.csv"); a = t1[(t1.scope == "all") & (t1.outcome == "ndvi_anom")]
g = lambda pn, fe, test: a[(a.panel == pn) & (a.fe == fe) & (a.test == test)].iloc[0]
for pn, fe, tag in (("P", "cell+season", "pub"), ("P", "cell+district x season", "dsfe"), ("E", "cell+season", "ext"),
                    ("E", "cell+district x season", "ext_dsfe")):
    r = g(pn, fe, "lead k=-1")
    N[f"t1.{tag}.lead_m1"] = float(r.estimate); N[f"t1.{tag}.lead_m1_p"] = float(r.p_cluster); N[f"t1.{tag}.lead_m1_pwcb"] = float(r.p_wcb)
    if pn == "E":
        r3 = g(pn, fe, "lead k=-3"); j = g(pn, fe, "joint leads")
        N[f"t1.{tag}.lead_m3"] = float(r3.estimate); N[f"t1.{tag}.lead_m3_p"] = float(r3.p_cluster)
        N[f"t1.{tag}.joint_F"] = float(j.F); N[f"t1.{tag}.joint_p"] = float(j.p_cluster)
N["t1.mde80"] = float(g("P", "cell+season", "lead k=-1").mde_80)
dl = t1[t1.scope.str.startswith("district:") & (t1.test == "lead k=-1") & (t1.panel == "P")]
N["t1.district_lead_min"] = float(dl.estimate.min()); N["t1.district_lead_max"] = float(dl.estimate.max())
N["t1.n_districts_tested"] = int(len(dl))
# ---- T2 -----------------------------------------------------------------------------------------------
t2 = t("t2_trend_adjusted.csv"); t2 = t2[(t2.outcome == "ndvi_anom") & (t2.k == "mean6-8")]
for fe, tag in (("cell+season", "pub"), ("cell+district x season", "dsfe")):
    for m in ("a", "b1", "b2", "b3"):
        r = t2[(t2.fe == fe) & (t2.method == m)].iloc[0]
        N[f"t2.{tag}.{m}.mean6_8"] = float(r.estimate); N[f"t2.{tag}.{m}.mean6_8_se"] = float(r.se); N[f"t2.{tag}.{m}.p"] = float(r.p)
H = t("t2_honestdid.csv"); H["inc0"] = (H.lb <= 0) & (H.ub >= 0); hrows = []
for (s, tg), gg in H.groupby(["spec", "target"]):
    o = gg[gg.restriction == "original"].iloc[0]
    rm = gg[gg.restriction == "relative_magnitude"].sort_values("M"); sd = gg[gg.restriction == "smoothness"].sort_values("M")
    r1 = rm[np.isclose(rm.M, 1)].iloc[0]; r05 = rm[np.isclose(rm.M, .5)].iloc[0]
    hrows.append({"spec": s, "target": tg, "orig": f"[{o.lb:.3f},{o.ub:.3f}]", "RM_0_5": f"[{r05.lb:.3f},{r05.ub:.3f}]",
                  "RM_1": f"[{r1.lb:.3f},{r1.ub:.3f}]", "breakdown_Mbar": rm[rm.inc0].M.min(), "breakdown_SD_M": sd[sd.inc0].M.min()})
hd = pd.DataFrame(hrows); hd.to_csv(TABLES / "t2_honestdid_summary.csv", index=False)
for _, r in hd.iterrows():
    N[f"t2c.{r.spec}.{r.target}.breakdown_Mbar"] = None if pd.isna(r.breakdown_Mbar) else float(r.breakdown_Mbar)
    N[f"t2c.{r.spec}.{r.target}.breakdown_SD_M"] = None if pd.isna(r.breakdown_SD_M) else float(r.breakdown_SD_M)
    N[f"t2c.{r.spec}.{r.target}.RM1"] = r.RM_1; N[f"t2c.{r.spec}.{r.target}.orig"] = r.orig
# ---- T3 -----------------------------------------------------------------------------------------------
t3 = t("t3_matching.csv").set_index("variant")
for v in t3.index:
    for c in ("pairs", "sample_lost_vs_published", "pair_km_median", "same_district_share", "max_abs_smd", "smd_preflood_ndvi_level",
              "smd_preflood_ndvi_trend", "k0", "k8", "mean6_8", "mean6_8_p", "lead_m1", "lead_m1_p", "joint_leads_p"):
        N[f"t3.{v}.{c}"] = float(t3.loc[v, c])
pdist = t("t3_pair_distance.csv").set_index("Unnamed: 0")
for q in ("10%", "50%", "90%"):
    N[f"t3.published.pair_km_{q.strip('%')}"] = float(pdist.loc[q, "published"])
# ---- T4 -----------------------------------------------------------------------------------------------
t4 = t("t4_reflood.csv")
for _, r in t4.iterrows():
    tag = r.variant.split(")")[0].strip("(") + ("" if pd.isna(r.get("mask")) else f".{r['mask']}") + \
          ("" if pd.isna(r.get("threshold")) else f".thr{r.threshold:g}") + (".share" if "share" in r.variant else "")
    if r.variant == "published":
        tag = "published"
    for c in ("n_pairs", "k0", "k8", "mean6_8", "mean6_8_p", "mean4_5", "k4", "k5", "flag_share_treated", "flag_share_control",
              "pairs_excluded_share", "share_of_persistent_gap_linked"):
        if c in r and pd.notna(r[c]):
            N[f"t4.{tag}.{c}"] = float(r[c])
# ---- T5 -----------------------------------------------------------------------------------------------
t5 = t("t5_inference.csv")
for _, r in t5[t5.outcome == "ndvi_anom"].iterrows():
    tag = r.target.replace(" ", "").replace("..", "_").replace("=", "")
    for c in ("estimate", "p_district", "p_wcb_district", "ci_wcb_lo", "ci_wcb_hi", "p_taluka", "G_taluka"):
        N[f"t5.{tag}.{c}"] = float(r[c])
# ---- T6 -----------------------------------------------------------------------------------------------
pl = t("t6_placebo.csv")
N["t6.placebo_pub"] = float(pl.iloc[0].estimate); N["t6.placebo_pub_p"] = float(pl.iloc[0].p)
N["t6.placebo_equals_lead"] = bool(pl.iloc[2].estimate == 1)
r = pl[pl.check.str.contains("ref k=-3")].iloc[0]; N["t6.placebo_rabi_rabi"] = float(r.estimate); N["t6.placebo_rabi_rabi_p"] = float(r.p)
for c in ("k0", "k8", "mean6_8"):
    r = pl[pl.check.str.contains(f"controls, {c}:")].iloc[0]; N[f"t6.pseudo.{c}.lo"] = float(r.lo); N[f"t6.pseudo.{c}.hi"] = float(r.hi)
loo = t("t6_loo.csv")
for c in ("k0", "k8", "mean6_8"):
    N[f"t6.loo.{c}.min"] = float(loo[c].min()); N[f"t6.loo.{c}.max"] = float(loo[c].max())
N["t6.loo.mean6_8.max_p"] = float(loo.mean6_8_p.max())
ds = t("t6_dose_terciles.csv")
for _, r in ds.iterrows():
    tag = "pub" if r.fe == "cell+season" else "dsfe"
    for c in ("k0", "k8", "mean6_8"):
        N[f"t6.dose.{tag}.q{int(r.tercile)}.{c}"] = float(r[c])

# ---- variant table (S1) and forest plot ------------------------------------------------------------------
V = [("Published specification", N["pub.mean6_8"], N["pub.k0"], 87447, "reference")]
V += [("Trend adj. b1 (linear, published lead)", N["t2.pub.b1.mean6_8"], np.nan, 87447, "T2"),
      ("Trend adj. b2 (linear, two leads, ext.)", N["t2.pub.b2.mean6_8"], np.nan, 87447, "T2"),
      ("Seasonal offset b3", N["t2.pub.b3.mean6_8"], np.nan, 87447, "T2"),
      ("District x season FE", N["t2.dsfe.a.mean6_8"], np.nan, 87447, "T1/T2"),
      ("District x season FE + trend b1", N["t2.dsfe.b1.mean6_8"], np.nan, 87447, "T2"),
      ("District x season FE + trend b2", N["t2.dsfe.b2.mean6_8"], np.nan, 87447, "T2")]
for v, lab in (("within_district", "Re-match within district"), ("max_50km", "Re-match <= 50 km"), ("max_100km", "Re-match <= 100 km")):
    V.append((lab, N[f"t3.{v}.mean6_8"], N[f"t3.{v}.k0"], int(N[f"t3.{v}.pairs"]), "T3"))
for _, r in t4[t4.variant != "published"].iterrows():
    lab = r.variant + ("" if pd.isna(r.get("mask")) else f" [{r['mask']}" + ("" if pd.isna(r.get("threshold")) else f", >= {r.threshold:g}") + "]")
    val = r.mean6_8 if pd.notna(r.mean6_8) else r.mean4_5
    V.append((lab + (" (mean k4-5)" if pd.isna(r.mean6_8) else ""), val, r.k0, int(r.n_pairs), "T4"))
V.append(("Leave-one-district-out (min)", N["t6.loo.mean6_8.min"], N["t6.loo.k0.min"], np.nan, "T6"))
V.append(("Leave-one-district-out (max)", N["t6.loo.mean6_8.max"], N["t6.loo.k0.max"], np.nan, "T6"))
S1 = pd.DataFrame(V, columns=["variant", "persistent_gap_mean_k6_8", "shock_k0", "pairs", "task"])
S1.to_csv(TABLES / "S1_persistent_gap_variants.csv", index=False)
N["range.persistent.all"] = [float(S1.persistent_gap_mean_k6_8.min()), float(S1.persistent_gap_mean_k6_8.max())]
N["range.shock.all"] = [float(S1.shock_k0.min()), float(S1.shock_k0.max())]
fig, ax = plt.subplots(figsize=(7, 0.32 * len(S1) + 1))
y = np.arange(len(S1))[::-1]
ax.scatter(S1.persistent_gap_mean_k6_8, y, color=["k" if t_ == "reference" else "C0" for t_ in S1.task], zorder=3)
ax.axvline(N["pub.mean6_8"], color="k", lw=0.8, ls="--"); ax.axvspan(-0.13, -0.10, color="0.9", zorder=0)
ax.set_yticks(y); ax.set_yticklabels(S1.variant, fontsize=7); ax.set_xlabel("persistent NDVI gap, mean of k = 6..8 (treated - control)")
ax.set_title("Persistent gap across robustness variants (shaded: -0.13 to -0.10)", fontsize=9)
fig.tight_layout(); fig.savefig(FIGS / "S1_persistent_gap_variants.png", dpi=200)
# supplement copies of the main tables
for src, dst in (("t1_pretrends.csv", "S2_pretrends.csv"), ("t2_honestdid_summary.csv", "S3_honestdid.csv"),
                 ("t3_matching.csv", "S4_matching_geography.csv"), ("t4_reflood.csv", "S5_reflooding_2025.csv"),
                 ("t5_inference.csv", "S6_inference.csv"), ("t6_loo.csv", "S7_loo.csv"), ("t6_dose_terciles.csv", "S8_dose.csv"),
                 ("t6_placebo.csv", "S9_placebo.csv")):
    t(src).to_csv(TABLES / dst, index=False)

(RV2 / "results/robustness_v2_numbers.json").write_text(json.dumps(N, indent=1, default=str))
lines = [f"{k} = {v}" for k, v in N.items()]
(RV2 / "results/robustness_v2_numbers.txt").write_text("\n".join(lines))
print("\n".join(lines)); print(S1.round(4).to_string(index=False))
