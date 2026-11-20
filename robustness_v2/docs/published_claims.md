# Claims of the published version on parallel trends, matching, persistence and re-flooding

**Source read:** the author's journal-submission draft of the
Natural Hazards submission NHAZ-S-26-06236: 2 cover pages, then manuscript pages 1-16 with line numbers. Locations
below give the manuscript page and line numbers.

The researcher identified the published version as Preprints.org doi:10.20944/preprints202610.1600.v1, which
blocks automated access. **That the preprint text is identical to this PDF is not verified**; the researcher
should confirm it.

The claims were listed on 2026-10-24 **before** any T1-T6 run. Verdicts were added after the runs and are not
softened.
- **Supported**: the new results agree with the claim as worded.
- **Weakened**: the claim's numbers reproduce, but new evidence narrows what they can support.
- **Contradicted**: the new results show the claim to be false.
- **Not tested**: no check here bears on the claim.

Every number is an audit key in `results/robustness_v2_numbers.txt` (script `09_t7_tables_audit.py`).

| ID | Location | Claim (paraphrased; numbers verbatim) | Verdict | Evidence |
|---|---|---|---|---|
| C1 | p1 L14-15 | 87,447 pairs, all seven covariates balanced, abs SMD below 0.03 | **Supported** (as stated) | Reproduced (T0, T3 published row: max abs SMD 0.026). But balance is reached only with distant controls: median pair distance 202 km, and only 7 % of pairs share a district. Every geographically local re-match (within district, <= 50 km, <= 100 km) has max abs SMD 0.31-0.34, on pre-flood NDVI level and trend (T3). |
| C2 | p1 L15; p6 L196-197 | "no pre-flood divergence (k = -1 coefficient +0.003, p = 0.43)"; treated and control "moved together before the flood" | **Weakened** (researcher-confirmed label) | The k = -1 estimate reproduces exactly (+0.0033, WCB p 0.44). Three other tests reject: (i) with a second pre-period lead (partial Rabi 2020-21), the joint test gives F 5.76, p 0.010; (ii) with district x season effects, k = -1 is +0.013 (WCB p 0.031), joint p < 0.001; (iii) a Rabi-to-Rabi placebo is +0.0082 (p 0.005). Flooded cells were gaining on controls by about 0.008 NDVI per year before the flood. The single published lead has a minimum detectable effect of 0.012 (80 % power). |
| C3 | p1 L16-17 | Shock -0.20; "recovered to -0.06 by Rabi 2023-24, settled at about -0.11 through Kharif 2026" | **Weakened** | Shock and path reproduce, and no variant changes the sign or significance of the shock or the persistent gap. The persistent gap (mean k = 6..8) ranges from -0.093 to -0.238 across 22 variants (Table S1). About 15 % of it (14.9 % v2 mask, 15.7 % v1) is associated with pairs flooded again in 2025 (T4). Within districts, HonestDiD bounds on the persistent gap include zero at Mbar = 1 (T2c). |
| C4 | p1 L17-18; p7 L208-211 | Survives a placebo shock, three calipers, leave-one-district-out, monotonic dose-response; placebo +0.0033 (SE 0.0056, p 0.56); LOO shock -0.204 to -0.193 | **Weakened** | LOO reproduces (shock -0.204 to -0.193). The new LOO of the persistent gap (-0.134 to -0.110, all p < 0.002) and the dose-response (also within district) support the claim. The placebo does not count as independent evidence (C5); a same-season placebo rejects (p 0.005). Calipers not re-run. |
| C5 | p4 L127 | Placebo = fake shock in Kharif 2021 on the two pre-flood seasons only | **Weakened** | Re-run: identical point estimate to the event-study lead (+0.00331), so it is the same contrast as the pre-trend test, not a separate check. (The published SE 0.0056 differs from the re-run 0.0042 with the published convention; the published placebo SE was not reproduced.) |
| C6 | p4 L107-109; p6 L188-189 | 1:1 NN on propensity logit, no replacement, caliper 0.1875; 87,447 of 87,948 matched; all covariates balanced | **Supported** | Caliper 0.1875 recomputed; pairs and balance reproduce. Not stated anywhere: pairs are a median 202 km apart (10th-90th percentile 54-384 km). |
| C7 | p6 L195-196 | Flooded cropland "was still 0.12 below them four years later" | **Weakened** | k = 8 -0.117 reproduces (WCB p < 0.001); -0.102 to -0.111 when 2025 re-flooded pairs are excluded or controlled; HonestDiD breakdown Mbar = 1.0 within districts. |
| C8 | p7 L204-206 | All post-flood coefficients significant at p < 0.001; narrowed to -0.058 in Rabi 2023-24, widened from Kharif 2024, stayed between -0.07 and -0.12 | **Supported** | Reproduced; WCB p < 0.001 and taluka-clustered p < 0.001 for k = 0, 3, 8 and the persistent mean (T5). |
| C9 | p8 L212-214 | Dose terciles: shock -0.131 / -0.193 / -0.280; Kharif 2026 -0.079 / -0.113 / -0.158 | **Supported** | Reproduced exactly; within districts, also monotone and steeper (k = 8: -0.086 / -0.124 / -0.190). |
| C10 | p8 L226-229; p15 L358-360 | Pre-flood seasonal differences between matched groups; "the event-study design differences these out" | **Weakened** | Constant pre-flood differences are removed by cell effects, but the differences were not constant: the Rabi gap changed by +0.008 between Rabi 2020-21 and Rabi 2021-22 (p 0.005). |
| C11 | p14 L320-323 | Renewed widening in Kharif 2024 and 2025 coincides with later monsoons; land "may flood or saturate again" | **Supported**, and quantified | In 2025, 17.7-18.1 % of treated cells (0.7-0.9 % of controls) meet the >= 3-detection rule over half their pixels. Excluding or controlling for them reduces the persistent gap by 13.5-15.7 %. The gap stays significant (-0.093 to -0.100). |
| C12 | p15 L361-362 | Spillovers onto controls would bias estimates toward zero | **Not tested** | Note: controls are mostly far from treated cells (median 202 km), so local spillovers are less likely than the claim implies. |
| C13 | p15 L363 | Inference rests on 22 district clusters, "a modest number" | **Supported** | Wild cluster bootstrap (Webb, 9,999) and 157 taluka clusters leave every headline at p < 0.001. |
| C14 | p15 L368-372 | About 0.11 below comparable cropland; "a clean pre-trend test, a null placebo and stable estimates across calipers and districts support reading this gap as an effect of the flood" | **Weakened** | The pre-trend test is clean only with one lead and season effects (C2); the placebo is the same test (C5); within districts, the persistent gap does not survive trend violations of the observed pre-period size (HonestDiD Mbar = 1.0); about 15 % is linked to 2025 re-flooding. The shock and the existence of a negative gap through Kharif 2026 hold in every variant. |
| C15 | p2 L45-46 | Event study covering one year before and four years after | **Supported** | One pre-period lead plus the reference; the power limit (MDE 0.012) is not stated in the paper. |
| C16 | p13 L303-307 | District estimates with few treated cells are less reliable than the pooled estimate | **Supported** | Malir (9 treated), Mithi (57), Tando Allahyar (117) are too small for the within-district tests (T1). |

**Contradicted: none.** No published number failed to reproduce, and no variant changed the sign or significance
of the shock or the persistent gap.
