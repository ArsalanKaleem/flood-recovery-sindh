# robustness_v2 decision log

Post-publication robustness audit of the flood-recovery preprint (Preprints.org, doi:10.20944/preprints202610.1600.v1,
version 1). Chronological. Existing files of this repository are not edited; everything new lives in `robustness_v2/`.

## 2026-10-24: setup and decision rule (written before any T1-T6 run)

### Where and how

- Location (researcher decision): `core-data/flood-recovery-sindh/robustness_v2/`. This copy has no git, so there
  is no start commit; traceability comes from this log, per-script environment logs and SHA-256 hashes of every
  input (`logs/input_hashes.json`).
- The original repository `C:\Projects\flood-recovery-sindh` is read only. It is used only for the monthly
  trajectories (`data/processed/trajectories/*.parquet`, 1.9 GB, not copied to core-data), which T3 needs
  because re-matched controls lie outside the saved `did_panel`. It has uncommitted changes of the researcher's
  (`docs/results_summary.md` modified, `gee_scripts/07c_export_grid_geojson.py` deleted), which are left alone.
- Python: the paper_b environment (Python 3.12.10; pinned in `robustness_v2/requirements.txt`), seed 20221001.
  R 4.6.1 (CRAN) + HonestDiD for T2c (researcher approved the install).
- The published version is a **preprint** (Preprints.org v1), not a journal article. Preprints.org blocks
  automated access, so the researcher supplies the PDF in `docs/published/`.

### Decision rule

1. The published specification is the reference: matched sample (`treated_t3`, 87,447 pairs), cell + season
   fixed effects, reference k = -2 (Kharif 2021), district-clustered SEs. Every variant is a sensitivity
   analysis shown side by side with it, never a replacement.
2. For every variant, report the persistent gap (k = 8, and mean over k = 6..8) and the shock (k = 0), and
   summarise the **range** across all variants, not only favourable ones.
3. Before T1-T6 run, `docs/published_claims.md` lists every claim of the preprint on parallel trends, matching
   quality, persistence and re-flooding (section, page). After the runs, each claim is marked supported,
   weakened or contradicted. The table is not softened.
4. Stop and ask when:
   - a baseline coefficient does not reproduce;
   - the persistent gap leaves about -0.10 to -0.13, or changes sign or significance, under a reasonable variant;
   - a variant loses more than about a third of the sample;
   - HonestDiD bounds include zero at modest violations (relative magnitude Mbar <= 1);
   - a published claim is contradicted;
   - an existing file would need editing.
5. "Modest violation" is fixed here as Mbar <= 1, i.e. post-period violations no larger than the largest
   pre-period deviation, before any bound is computed.
6. Only one pre-period lead exists in the published panel (k = -1; k = -2 is the reference). Researcher decision:
   add a second lead k = -3 from the partial Rabi 2020-21 season (Jan-Apr 2021, 4 of 6 months) as a labelled
   extension built from the monthly trajectories, and report every pre-trend test with and without it.
7. The "about 15 %" re-flooding figure is Paper B's (`paper_b/docs/decision_log.md`): the persistent gap b_P
   (mean k = 6..8) moved from -0.116 to -0.099 when pairs with either member flagged in 2025 were excluded. T4
   recomputes it exactly and states its definition.

## 2026-10-24: T0 and the extra lead

- **T0 PASS** (`00_t0_reproduce.py`): PanelOLS reproduces all 20 published NDVI/EVI coefficients and SEs exactly
  (diff 0). Shock k=0 -0.2015 (SE 0.0096); smallest gap k=3 -0.0576; widening again at k=4 -0.1123; k=8 -0.1167;
  mean k=6..8 -0.1158. The fast demeaned estimator in `_rv2.py` matches the coefficients exactly.
  - Its SEs match PanelOLS within 0.11 % after adopting the published convention (CR1 x G/(G-1): linearmodels
    applies the cluster correction twice); a residual degrees-of-freedom difference of 0.1 % remains. All variants
    use this convention.
- **Extra lead k = -3** (`01_extra_lead.py`): rebuilt from the original monthly trajectories (read only).
  - Validation: Kharif 2021 and Rabi 2021-22 recomputed the same way equal did_panel exactly for all 174,894
    matched cells.
  - k = -3 covers 174,812 cells with 4 months and 82 with 3, clipped at the panel's winsorisation bounds.
- **HonestDiD normalisation**: HonestDiD requires the reference period to be the one just before treatment. Its
  inputs are therefore re-estimated with reference k = -1. That shifts every coefficient by the published
  b_-1 = +0.0033; the published reference k = -2 stays the reference for all other tables.
- R 4.6.1 download from CRAN: the first attempt was incomplete (MD5 mismatch); it is being resumed and is checked
  against CRAN's md5sum before installation.

## 2026-10-24: claims list, T1, T2 (a, b)

- `docs/published_claims.md` written before T1-T6, with 16 claims (C1-C16).
  - Source: the NHAZ-S-26-06236 manuscript draft PDF supplied by the researcher. Whether the Preprints.org v1 text is identical is not verified.
- **T1** (`02_t1_pretrends.py`; district clusters, published SE convention; WCB Webb 9,999):
  - published spec: lead k=-1 +0.0033 (SE 0.0042, p 0.44, WCB p 0.44);
  - extension: k=-3 -0.0049 (p 0.16, WCB p 0.21); **joint test of the two leads F = 5.76, p = 0.010**;
  - district x season FE: k=-1 +0.0132 (p 0.009, **WCB p 0.031**), k=-3 -0.0028, joint F = 33.9, p < 0.001;
  - EVI: published lead +0.0006 (p 0.86), joint with the extension p 0.054; district x season k=-1 +0.0098 (WCB p 0.046).
  - Pattern: Rabi 2020-21 -0.005, Kharif 2021 0, Rabi 2021-22 +0.003. Flooded cells gained on controls by about 0.008 NDVI over the pre-flood year.
  - Per district (cell-clustered, so it ignores spatial correlation and over-rejects): leads range from -0.038 to +0.050 (Kashmore +0.050, Shikarpur +0.026, Larkana +0.023, Jacobabad +0.023 at k=-1). Malir, Mithi and Tando Allahyar were skipped (< 200 treated).
  - Power: minimum detectable lead (80 %) about 0.012 (5.8 % of the shock).
- **T2 (b)** (`03_t2_trend_sensitivity.py`): NDVI, published FE, persistent mean k=6..8:
  - (a) unadjusted -0.116 (SE 0.020);
  - b1 linear from the published lead -0.146 (0.051);
  - b2 LS linear over three leads (extension) -0.152 (0.028);
  - b3 seasonal offset -0.117 (0.020).
  - Under district x season FE: -0.119 / -0.238 / -0.195 / -0.124.
  - **Bias direction verified from the signs**: b_-1 > 0, so every trend adjustment makes the gap MORE negative. All stay significant.
  - Shock k=0 moves from -0.202 to between -0.208 and -0.209 (published FE).
- **Stop conditions reached (rule 4)**:
  - the persistent gap leaves -0.10 to -0.13 under trend-adjusted variants, in the direction of a LARGER deficit (-0.146 to -0.238);
  - C2 ("no pre-flood divergence", "moved together before the flood") is weakened by the joint two-lead test (p = 0.010) and the within-district lead (WCB p = 0.031).
  - Paused for the researcher before T3-T6. R 4.6.1 download still resuming.

## 2026-10-24: researcher instruction, T3, T4

- Researcher: continue T3-T6 and HonestDiD; mark C2 as weakened; record the trend-adjusted range. Stop again only
  for a sign or significance change, > 1/3 sample loss, or HonestDiD bounds including zero at Mbar <= 1.
- **Recorded trend-adjusted range** (T2 b, NDVI persistent mean k = 6..8): -0.117 to -0.152 (published FE),
  -0.124 to -0.238 (district x season FE). Every adjustment makes the gap larger in magnitude.
- R 4.6.1 installed per user (MD5 7907f3a2... matches CRAN), HonestDiD 0.2.8 from CRAN (`logs/r_packages.csv`).
- **T3** (`05_t3_matching.py`; published propensity, caliper 0.1875, greedy order random_state 42):
  - Published pairs are a median 202 km apart (90 % 384 km); 7.3 % share a district.
  - Within district: 78,966 pairs (lose 9.7 %), median 35 km.
  - <= 50 km: 71,549 (lose 18.2 %), median 8.8 km. <= 100 km: 73,857 (lose 15.5 %), median 11.1 km.
  - **Persistent mean k = 6..8 holds: -0.112 / -0.114 / -0.115** (published -0.116); k = 8: -0.123 / -0.125 / -0.125.
  - Shock: -0.187 / -0.173 / -0.176 (published -0.202).
  - **But local matches are imbalanced**: max |SMD| 0.31-0.34, on pre-flood NDVI level (-0.31 to -0.34) and trend (+0.27 to +0.31). Leads fail: k = -1 +0.011 to +0.012 (p 0.037 to < 0.001), joint p < 0.001.
  - No geographically local match reproduces the published balance. Local controls differ systematically in pre-flood vegetation, consistent with the T1 within-district lead.
- **T4** (`06_t4_reflood.py`; Paper A 2025 masks, v1 and v2 dry-season corrected; Paper B flag rule):
  - Flagged: treated 18.1 % (v1) / 17.7 % (v2); controls 0.9 % / 0.7 %.
  - **"About 15 %" made exact**: 1 - b_P(excl.)/b_P(all) = **15.7 % (v1) / 14.9 % (v2)**. With the looser flag (>= 10 % of pixels): 14.1 % / 13.5 %.
  - Persistent mean k = 6..8 across the re-flooding variants: -0.093 to -0.100, all p < 0.001.
    - excluded pairs: -0.098 (v1), -0.099 (v2);
    - flag x season control: -0.099;
    - share x season control: -0.093 / -0.094;
    - truncated before the 2025 monsoon (k <= 5): k=4 -0.112, k=5 -0.074, mean k=4..5 -0.093.
  - **This is slightly outside the -0.10 to -0.13 band, on the smaller side; no sign or significance change.**
  - **Sample-loss trigger**: the looser-flag exclusion drops 35.4 % (v1) and 33.5 % (v2) of pairs, above 1/3. Its estimates are -0.0995 / -0.1001, the same as the main exclusion.
  - Flag shares are high among treated cells in Matiari 0.73, Mithi 0.63 (v1) / 0.46 (v2), Jamshoro 0.59, Kashmore 0.56, Sukkur 0.48. Mithi has 57 treated cells, and its v1 -> v2 drop shows desert-margin false detections.

## 2026-10-24: HonestDiD, T6 (a, b); researcher delegated all further choices

- The researcher went to sleep with the instruction "research and choose everything yourself ... continue doing the
  work as you think will be most novel and concrete". Choices from here on are mine and logged here; nothing is
  sent or published.
- **T2 (c) HonestDiD** (`03b_t2_honestdid.R`, HonestDiD 0.2.8, R 4.6.1; reference k = -1; district-clustered
  covariance; summary in `results/tables/t2_honestdid_summary.csv`). The default grid returned an empty set for
  k = 0, so the relative-magnitude runs use an explicit grid (-1 to 1, 2,000 points).
  - Published specification (cell + season FE, 1 pre-period):
    - persistent mean k = 6..8: original CI [-0.163, -0.076]; relative magnitudes at Mbar = 1 [-0.233, -0.051];
      **breakdown Mbar = 1.75**;
    - k = 8: breakdown Mbar = 1.75;
    - smoothness: breakdown M = 0.0025 per season.
  - Extension (2 pre-periods), cell + season FE: mean k = 6..8 breakdown Mbar = 1.25; **k = 8 breakdown Mbar = 1.0**.
  - District x season FE (either panel): **mean k = 6..8 and k = 8 break down at Mbar = 1.0** (CI at Mbar = 1:
    [-0.324, 0.017]); smoothness M = 0.005.
  - Shock k = 0 never includes zero (Mbar <= 2, M <= 0.02).
  - **Stop condition 4 (bounds include 0 at Mbar <= 1) is met by the within-district and extension variants**, at
    exactly Mbar = 1. Reading: if post-flood season-to-season violations can be as large as the largest pre-flood
    one (0.013 within districts), they can accumulate over eight seasons to about the size of the gap. The
    persistent gap is therefore NOT robust to trend violations of the observed pre-period magnitude within
    districts. The shock is robust.
- **T6 (a)** (`08_t6_further.py`):
  - The published placebo re-run gives +0.00331 (SE 0.00418, p 0.437), **identical to the event-study lead k = -1**:
    the "placebo" is the lead test, not independent evidence (C4/C5).
  - Extension placebo, fake shock at Rabi 2021-22 against Rabi 2020-21 (same season type): **+0.0082 (SE 0.0026,
    p 0.005)**.
  - 200 pseudo-treated draws among controls: k = 0, k = 8 and the persistent mean are centred on 0, with 95 % within
    +-0.003; the inference machinery is not producing spurious effects.
- **T6 (b)** LOO, 22 fits: shock -0.204 to -0.193 (reproduces the published range); k = 8 -0.137 to -0.110;
  persistent mean -0.134 (without Dadu) to -0.110 (without Kashmore). All p < 0.002.
- **T5** (`07_t5_inference.py`): WCB (district, Webb, 9,999) p < 0.001 for k = 0, 3, 8 and the persistent mean.
  - WCB 95 % interval for the persistent mean: -0.157 to -0.074.
  - Taluka clustering (OSM admin level 7): 157 clusters, including 49 singleton cells outside all polygons; p < 0.001.
  - Lead k = -1: WCB p 0.44, taluka p 0.27.
- **T6 (c)** dose terciles (cut points 5.06, 9.03 detections):
  - published FE: persistent -0.082 / -0.113 / -0.152 (reproduces the published Kharif 2026 -0.079 / -0.113 / -0.158 at k = 8);
  - district x season FE: -0.081 / -0.115 / -0.173.
- T3 ran with cell centroids read from `paper_b/data/b1_cells.parquet`. `01b_cell_centroids.py` now makes them inside robustness_v2, identical to 0.0 m, and `05_t3_matching.py` reads that file.
- **T7 done**:
  - `docs/published_claims.md` verdicts: 8 supported, 7 weakened, 1 not tested, 0 contradicted;
  - `docs/robustness_v2_summary.md`;
  - `docs/paper_b_disclosure.md`;
  - `docs/editor_message_draft.md` (NOT sent);
  - `docs/reproduction_manifest_v2.md`;
  - supplement tables S1-S9 and the forest plot;
  - audit `09_t7_tables_audit.py` (329 keys).
  - Across the 22 variants: persistent gap -0.093 to -0.238; shock -0.173 to -0.228.
