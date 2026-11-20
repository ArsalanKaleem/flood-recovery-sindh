# Robustness audit of the flood-recovery paper: what held, what weakened, what changed

Audit of the published flood-recovery paper (Preprints.org doi:10.20944/preprints202610.1600.v1; the text read is
the Natural Hazards submission NHAZ-S-26-06236). Run 2026-10-24 in `robustness_v2/`; no existing file of the
repository was edited. Numbers come from `results/robustness_v2_numbers.txt` (printed by `09_t7_tables_audit.py`);
per-claim verdicts are in `docs/published_claims.md`.

## In one paragraph

The flood shock is robust. Kharif 2022 NDVI fell about 0.17 to 0.23 below matched controls in every variant tried.
A negative gap persisting through Kharif 2026 also survives every variant, in sign and significance: re-matching
locally, district x season effects, excluding re-flooded land, wild-bootstrap inference, finer clustering,
dropping districts. Its **size** is less certain than the paper states: across 22 variants it runs from -0.093 to
-0.238, against the published -0.116. Its **interpretation as purely a 2022 flood effect** is weaker than the paper
says, for three reasons:
- the pre-flood trends are not clean once a second pre-period season or within-district comparisons are used;
- about 15 % of the persistent gap goes with land that flooded again in 2025;
- within districts, the persistent gap does not survive post-flood trend violations as large as the largest
  pre-flood one (HonestDiD breakdown at Mbar = 1).

No published number is wrong, and no claim is contradicted. Of the sixteen claims:
- eight are supported (C1, C6, C8, C9, C11, C13, C15, C16); C1 with a caveat on matching distance, C11 now
  quantified;
- seven are weakened (C2, C3, C4, C5, C7, C10, C14);
- one is not tested (C12).

## What held

- **Reproduction (T0).** All 20 published NDVI and EVI coefficients and SEs reproduce exactly from the saved panel.
- **The shock.** k = 0 ranges from -0.173 to -0.228 across variants and never loses significance. It is robust
  to HonestDiD bounds up to Mbar = 2 and smoothness M = 0.02.
- **Inference (T5).** The wild cluster bootstrap with 22 districts (Webb weights, 9,999 draws) and clustering by
  157 talukas leave the shock, k = 3, k = 8 and the persistent mean at p < 0.001. WCB 95 % interval for the
  persistent mean: -0.157 to -0.074.
- **Leave-one-district-out (T6).** Shock -0.204 to -0.193 (as published); persistent mean -0.134 (without Dadu) to
  -0.110 (without Kashmore), all p < 0.002.
- **Dose-response (T6).** The published terciles reproduce, and within districts the gradient is steeper:
  persistent gap -0.081 / -0.115 / -0.173 from the lowest to the highest flood-duration tercile.
- **Pseudo-treatment (T6).** Randomly labelling half of the control cells "treated" (200 draws) gives effects
  within +-0.003, so the estimator does not manufacture gaps.

## What weakened

- **Parallel trends (T1).** The published test uses one lead (Rabi 2021-22 against Kharif 2021), with a minimum
  detectable effect of 0.012.
  - Adding the partial Rabi 2020-21 season (Jan-Apr only; a labelled extension) gives two leads, -0.005 and +0.003.
    They reject jointly (p = 0.010).
  - A same-season comparison (Rabi 2021-22 against Rabi 2020-21) gives +0.008 (p = 0.005).
  - With district x season effects, which compare cells within the same district, the published lead is +0.013
    (WCB p = 0.031).
  - Reading: flooded cells were greening slightly relative to controls in the year before the flood. The drift is
    small next to the shock (4 to 7 %), but not zero.
- **Direction of the bias (T2).** The drift runs *upward* for flooded cells, so extrapolating it makes the
  estimated gap **larger** in magnitude, not smaller:
  - persistent mean -0.146 (linear trend from the published lead), -0.152 (trend through both leads), -0.117
    (seasonal offset only);
  - with district x season effects: -0.124 to -0.238.
- **Sensitivity bounds (T2c, HonestDiD, Rambachan and Roth 2023).**
  - With the published specification, the persistent gap stays negative for post-flood violations up to 1.75 times
    the largest pre-flood one.
  - Within districts, or with the second lead, it breaks down at Mbar = 1.0 (k = 8, and the mean of k = 6..8 within
    districts). If the post-flood drift between seasons can be as large as the pre-flood drift, it can add up over
    eight seasons to the size of the gap.
  - Under smoothness restrictions it breaks down at M = 0.0025 to 0.005 per season.
  - The four-year persistence claim therefore rests on assuming that post-flood trend violations stay smaller than
    those seen before the flood.
- **The placebo (T6).** The published placebo (fake shock in Kharif 2021 on the two pre-flood seasons) is
  numerically the same contrast as the event-study lead (+0.0033). It is not independent evidence.
- **Matching geography (T3).** Matched controls are a median 202 km from their treated cells (54-384 km for the
  10th-90th percentile), and only 7 % of pairs share a district.
  - Re-matching within district, or within 50 or 100 km, keeps 82-90 % of pairs.
  - The persistent gap barely moves (-0.112 to -0.115), and the shock shrinks to -0.173 to -0.187.
  - But local controls are imbalanced on pre-flood vegetation (abs SMD 0.31-0.34) and their pre-trend tests fail.
    No local match reproduces the published balance; the published balance depends on distant controls.

## What changed

- **Re-flooding in 2025 (T4).** Using Paper A's 2025 Sentinel-1 mask with the same 3-detection rule over at least
  half of a cell's pixels:
  - 17.7 % (v2 dry-season-corrected mask) to 18.1 % (v1) of flooded cells flooded again in 2025, against
    0.7-0.9 % of controls.
  - Excluding those pairs, or controlling for them, moves the persistent gap from -0.116 to -0.093 to -0.100. That
    is a 13.5-15.7 % reduction, so **about 15 % of the persistent gap is associated with 2025 re-flooding**.
  - Cutting the panel before the 2025 monsoon gives -0.093 (mean of Kharif 2024 and Rabi 2024-25).
  - The paper offers re-flooding as one explanation for the renewed widening; this quantifies it.
  - Limitation: the 2025 mask has low precision near the desert margin (Dynamic World agreement kappa 0.39 in
    Paper A). The v2 correction changes the result little.

## What this means for the paper's claims

- Supported as written: the 2022 shock, its dose-response, its geographic concentration, and inference with 22
  clusters.
- Should be qualified:
  - "no pre-flood divergence" (true for the one published lead only);
  - the placebo as a separate check;
  - "about -0.11 through Kharif 2026" (a range of about -0.09 to -0.15 under reasonable single adjustments, with
    the within-district bound breaking at Mbar = 1);
  - reading the whole persistent gap as an effect of the 2022 flood (about 15 % goes with 2025 re-flooding).
- None of this reverses a finding. Whether a correction or addendum is warranted is the author's decision; the
  draft message in `editor_message_draft.md` is for that case only.

## Deviations from the prompt, and choices made by me

- Location: `core-data/flood-recovery-sindh/robustness_v2` (researcher's choice), so there is no git commit.
  Traceability comes from input SHA-256 hashes (`logs/input_hashes.json`) and per-script environment logs.
- Reference "published" text = the NHAZ submission PDF, because Preprints.org blocks automated access.
- Python 3.12.10 (environment pinned in `requirements.txt`); R 4.6.1 with HonestDiD 0.2.8 (`logs/r_packages.csv`).
- HonestDiD uses reference k = -1, as the package requires (all other tables use the published k = -2).
- The relative-magnitude grid was set explicitly (-1 to 1, 2,000 points), because the default returned an empty set
  for k = 0.
- The looser re-flooding flag (>= 10 % of pixels) loses more than a third of pairs (33.5-35.4 %). It is reported as
  a sensitivity, with the same result (-0.100 / -0.0995).
- Calipers were not re-run (the published caliper check moved the shock by less than 0.0001).
