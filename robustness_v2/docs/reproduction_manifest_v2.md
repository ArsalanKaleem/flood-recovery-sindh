# robustness_v2 reproduction manifest

This adds to `docs/reproduction_manifest.md`; that file is unchanged. Run from `robustness_v2/`, in this order.
Seed 20221001 throughout. Each run writes the Python and package versions to `logs/<script>.env.json`. Input
SHA-256 hashes are in `logs/input_hashes.json`.

| Step | Command | Needs | Writes | Time |
|---|---|---|---|---|
| T0 | `python 00_t0_reproduce.py` | `../data/processed/did_panel.parquet`, published tables | `t0_reproduction.csv` | ~3 min |
| ext | `python 01_extra_lead.py` | original repo trajectories (read only, `C:\Projects\flood-recovery-sindh\data\processed\trajectories`) | `data/extra_lead_km3.parquet` | ~3 min |
| cells | `python 01b_cell_centroids.py` | `../data/processed/analysis_grid.gpkg` | `data/cells.parquet` | ~1 min |
| T1 | `python 02_t1_pretrends.py` | panel, extension, GADM | `t1_pretrends.csv`, `figures/t1_leads.png` | ~15 min |
| T2 a,b | `python 03_t2_trend_sensitivity.py` | panel, extension | `t2_trend_adjusted.csv`, `data/honestdid_inputs/` | ~5 min |
| T2 c | `Rscript 03b_t2_honestdid.R` | R 4.6.1, HonestDiD 0.2.8 | `t2_honestdid.csv` | ~20 min |
| panel | `python 04_season_panel_all.py` | trajectories | `data/season_panel_all.parquet` | ~5 min |
| T3 | `python 05_t3_matching.py` | master, season panel, cells | `t3_matching.csv`, `t3_pair_distance.csv` | ~15 min |
| T4 | `python 06_t4_reflood.py` | `core-data/paper_a/data/raw/s1_flood/s1_{flood,dry}_2025_30m.tif` | `t4_reflood.csv` | ~5 min |
| T5 | `python 07_t5_inference.py` | Geofabrik Pakistan 2026-07-12 extract (`GEOFABRIK_DIR`) | `t5_inference.csv` | ~10 min |
| T6 | `python 08_t6_further.py` | panel, extension, master | `t6_*.csv` | ~10 min |
| T7 | `python 09_t7_tables_audit.py` | all tables above | `S1-S9`, `robustness_v2_numbers.txt/json`, `figures/S1_...png` | seconds |

`09_t7_tables_audit.py` also derives `t2_honestdid_summary.csv` from `t2_honestdid.csv`. Python environment: `requirements.txt` (pip freeze of Python 3.12.10).
