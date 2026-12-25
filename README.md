# gandaki-chirps-v3-evaluation

Analysis code for the paper

> Bhattarai, M., Luitel, S., Rayamajhi, D., Thapa, S. (2026). Rain-shadow overestimation by CHIRPS v3 in the central Himalaya: evaluation against 64 rain gauges in the Gandaki River Basin, Nepal. *Journal of Hydrology: Regional Studies* (submitted). DOI: to be added.

Repository: https://github.com/Missionbhattarai/gandaki-chirps-v3-evaluation

The code compares CHIRPS v3.0 daily precipitation (final, `rnl` variant; `sat` variant and the Legates–Willmott undercatch factors in post-hoc amendment A5) with Department of Hydrology and Meteorology (DHM) rain-gauge records at 64 in-basin gauges (plus 12 near-boundary gauges for sensitivity), 2011–2022, with a secondary 1981–2022 analysis at long-record gauges. It produces the statistics, tables and figures of the paper. The analysis followed a written protocol with amendments A1–A5 and 10b; analyses added later (A4, A5, r39, r40, r42, r56, r57, r59) are listed in Table S9 of the supplement.

## Data

| Data | Source | In this repository? |
|---|---|---|
| DHM daily rain-gauge records, 1980–2022 (one workbook) | Department of Hydrology and Meteorology, Government of Nepal. **Not redistributable**: request the data from DHM. | No |
| Earlier DHM station workbooks (used only by `10_station_master.py` for the workbook coordinates of two stations, amendment A2) | DHM, as above | No |
| CHIRPS v3.0 daily final, `rnl` 1981–2022 and `sat` 2011–2022, basin window | Climate Hazards Center, UCSB, https://data.chc.ucsb.edu/products/CHIRPS/v3.0/ (CC BY 4.0). Download with `scripts/01_acquisition/acq_chirps_v3.py`, which reads only the basin window of each global GeoTIFF. | No |
| CHPclim v2 monthly climatology (1991–2020) and CHIRP v3.0 monthly, 2011–2022, basin window | https://data.chc.ucsb.edu/products/CHPclim/v2/ and https://data.chc.ucsb.edu/products/CHIRP/v3.0/ . Download with `scripts/01_acquisition/acq_chirp_v3_chpclim2_monthly.py`. | No |
| CHIRPS v3 Legates–Willmott correction factors (12 monthly 0.5° GeoTIFFs) | https://data.chc.ucsb.edu/products/CHIRPS/v3.0/diagnostics/legates-willmott_corrections/ ; URLs and SHA-256 in `data/manifests/CHIRPS_v3_undercatch_download_log.csv` | No (public; download manually) |
| CHC monthly lists of stations used in CHIRPS v3 (`global.stationsUsed.v3.YYYY.MM.csv`, `monthly_station_data_*.csv`) | https://data.chc.ucsb.edu/products/CHIRPS/v3.0/diagnostics/ ; URLs and SHA-256 in `data/manifests/CHC_CHIRPSv3_station_lists_download_log.csv` | Derived Nepal-region extract only (see below) |
| DHM official meteorological station list (PDF) | https://dhm.gov.np/uploads/dhm/downloads/Meteorological_station_list.pdf ; SHA-256 in `data/manifests/DHM_met_station_list_download_log.csv` | No (public; download manually) |
| DHM "Published Station List 2019" (PDF; used by `parse_dhm_station_list.py` for the hydrometric stations of the D9 catchment step) | https://dhm.gov.np/assets/vendors/fileman/Uploads/Published_Station_List_2019_Final1.pdf (as recorded in the project notes; the PDF itself was not archived) | No |
| Basin polygon `gandaki_basin.shp` | HydroBASINS level 6 polygon (`hybas_as_lev06_v1c`, clipped), WGS84, as recorded in the project's dataset audit. The licence terms were not recorded in the project; obtain HydroBASINS from HydroSHEDS and check its licence. | No |
| DEM `gandaki_dem.tif` (1 arc-second, WGS84, int16, SHA-256 `c91bc0e1…aec3a2`) | **Source not documented in the project.** Users must supply an equivalent 1 arc-second DEM; results that depend on it (band areas, cell-mean elevations, Fig. 1 relief) may differ slightly. | No |
| Nepal boundary `Nepal.shp` (Nagarkot datum; Fig. 1 and the D9 step) | Source not documented in the project | No |

### Files included in `data/`

Only small, non-restricted files are included. None contains daily or monthly DHM values.

- `data/metadata/gauge_locations.csv`, `Gandaki_DHM_rain_gauges.kmz`: index, name, district, latitude, longitude, elevation and group of the 76 gauges (the KMZ supplied with the paper).
- `data/04_Processed_Data/expanded_eval_2011_2022_2026-12-20/…` and `…/expanded_eval_1981_2022_secondary_2026-12-20/…`: per-gauge and network summary statistics (skill metrics with bootstrap intervals, period-mean annual totals and ratios, error-diagnosis terms, gradient estimators, lag-0/lag −1 daily r) with their `run_record.json` (seeds). These are the inputs of the figure scripts, so Figures 2, 3, 5, 6, S1–S3 and the graphical abstract can be regenerated without DHM data (Figures 1 and 4 also need the DEM grid and the polygons). The intervals in `r40_referee_robustness` for slopes and ratios are superseded by `r57_bootstrap_50000`.
- `data/04_Processed_Data/layers_elevation_2026-12-25_B50000/`: CHIRPS/gauge ratios by elevation band and at each construction step of CHIRPS v3 (r59; input of Figure 5).
- `data/metadata/figure_gauge_coordinates_76.csv`: coordinates of the 76 gauges as used in the maps.
- `data/04_Processed_Data/chc_station_list_matching_2026-12-09_all168/chc_stationsUsed_unique_stations_nepal_region.csv`: Nepal-region extract of the public CHC used-station lists (input to r31 and r39).
- `data/manifests/`: download URLs and SHA-256 checksums of the public files.

### Available from the corresponding author on request

Station selection table (`station_selection_all271.csv`, needed by r39 and r43), DEM-derived grids (`grid_products.npz`), full r10 output tables, QC-flag tables, the hydrometric station metadata used for the context outlines in Fig. 1, and the written protocol with amendments. Daily and monthly DHM series can only be obtained from DHM.

## Folder layout

All paths are built from one root, `GANDAKI_ROOT` (environment variable; default: the `data/` folder of this repository). Below it the scripts expect the project layout:

```
<GANDAKI_ROOT>/
  01_Raw_Data/
    01_DHM_Station_Data/DHM_PCP_1980_2022_Removed_610 (1).xlsx      (from DHM; r27 checks its SHA-256)
    05_Other_Data/gandaki_basin.shp, gandaki_dem.tif, Nepal_Boundary/Nepal.shp
    06_Public_Acquired/CHIRPS_v3_daily/{rnl,sat}/chirps_v3_<prod>_<year>_basinbox.npz   (written by acq_chirps_v3.py)
    06_Public_Acquired/CHIRPS_v3_undercatch/legates_corrfactor_0.5Deg.90N90S.MM.tif
    06_Public_Acquired/CHC_CHIRPSv3_station_lists/global.stationsUsed.v3.*.csv, monthly_station_data_*.csv
    06_Public_Acquired/DHM_met_station_list/Meteorological_station_list.pdf
  04_Processed_Data/   (outputs; several scripts read earlier outputs from the fixed folder names below)
```

The scripts build paths with Windows separators (`\`), as in the original project; run them on Windows, or adapt the separators.

## Run order

Run every script with `python -I`. Output folders must not exist yet (scripts never overwrite). `<PD>` = `<GANDAKI_ROOT>\04_Processed_Data`; `<E>` = `<PD>\expanded_eval_2011_2022_2026-12-20`. Scripts in `03_evaluation` marked "via r29" are run as `python -I scripts\03_evaluation\r29_run_expanded.py <script> <output>`; r29 substitutes the expanded-network data module `precip_data_x.py`, which applies the QC rules R01–R03 (flag and mask only). Default `GX_PERIOD=2011-2022`, `GX_SET=primary`.

| Step | Script (folder) | Main inputs | Output (folder name expected downstream) |
|---|---|---|---|
| 1 | `acq_chirps_v3.py run rnl 1981 2022`; `run sat 2011 2022` (01) | CHC server | `01_Raw_Data\06_Public_Acquired\CHIRPS_v3_daily\{rnl,sat}` |
| 2 | manual download (see Data) | CHC, DHM web sites | LW factors, CHC station lists, DHM station list PDF |
| 3 | `parse_dhm_station_list.py <pdf> <csv>` (02) | Published Station List 2019 PDF | `<PD>\d9_topology_verification\reference\dhm_published_station_list_2019_rows_in_study_window.csv` |
| 4 | `d9_flow_model.py 9 <PD>\d9_topology_verification\run_270m_fifo`; `d9_flow_model.py 3 …\run_090m_fifo` (02) | DEM, basin and Nepal polygons, step 3 | `grid_products.npz` (270 m and 90 m) |
| 5 | `r1_dem_band_areas_full.py <PD>\elevation_band_areas_full_dem` (02) | DEM, basin polygon | band areas |
| 6 | `r4_catchment_chirps_and_bands.py <PD>\d9_topology_verification\run_090m_fifo <PD>\catchment_climate_chirps_v3` (02) | step 4 (90 m), CHIRPS rnl | catchment band areas (read by r10) |
| 7 | `10_station_master.py` (02; writes `<PD>\phase2a`) | earlier DHM workbooks, basin polygon | `station_master.csv` |
| 8 | `r27_extract_dhm_1980_2022.py <PD>\dhm_1980_2022_extract_2026-12-20` (02) | DHM 1980–2022 workbook | daily long table, station inventory |
| 9 | `r28_station_selection_expanded.py <step 8> <PD>\station_selection_expanded_2026-12-20` (02) | step 8, DHM list PDF, basin polygon, step 4, step 7 | `station_selection_all271.csv` |
| 10 | `r17_chc_station_matching.py <PD>\chc_station_list_matching_2026-12-09_all168` (02) | CHC station lists (+ legacy tables, see Limitations) | `chc_stationsUsed_unique_stations_nepal_region.csv` (included) |
| 11 | `r11_metric_unit_tests.py <log>` (03) | none | test log |
| 12 | via r29: `r10_precip_eval_v2.py <E>\r10_core` | steps 1, 5, 6, 8, 9 | station metrics, summaries, LOSO, sensitivity variants (incl. lag −1) |
| 13 | via r29: `r10b_bootstrap_v2.py <E>\r10b_bootstrap` | as above | year-block / stationary bootstrap intervals |
| 14 | via r29: `r19_dhm_precip_homogeneity_screening.py <E>\r19_homogeneity_primary` | gauges | break screening flags |
| 15 | via r29: `r25_error_diagnosis.py <E>\r25_diagnosis` | as step 12 | D1–D3 |
| 16 | via r29: `r30_gradient_compression.py <E>\r30_gradient` | as step 12 | D4-net slope, per-gauge mean annual totals |
| 17 | via r29: `r33_robustness_checks.py <E>\r33_robustness` | as step 12 | P1–P3 (A4) |
| 18 | via r29: `r34_sat_vs_rnl_and_undercatch.py <E>\r34_sat_vs_rnl_undercatch` | + CHIRPS sat, LW factors | A5 rnl vs sat, undercatch-adjusted ratios |
| 19 | via r29: `r40_referee_robustness.py <E>\r40_referee_robustness` | as step 12 | gradient estimators, leeward excess, close pairs, seasonal r |
| 20 | via r29: `r42_lag_daily_r_fix.py <E>\r42_lag_fix` | + CHIRPS sat | daily r at lag 0 / lag −1, rnl and sat |
| 21 | `set GX_SET=long`, `set GX_PERIOD=1981-2022`; via r29: `r31_long_record_secondary.py <PD>\expanded_eval_1981_2022_secondary_2026-12-20`, and `r19_dhm_precip_homogeneity_screening.py …\r19_homogeneity_long` | as step 12, step 10 output | skill by period, representativeness, long-record break flags |
| 22 | `r39_chc_match_all64_2011_2024.py <PD>\chc_match_all64_2011_2024_2026-12-20` (03) | step 9, step 10 output | CHC proximity of the 64 gauges |
| 20a | via r29: `r57_bootstrap_more_resamples.py <E>\r57_bootstrap_50000` | as step 12 | slopes and ratios with 50,000 resamples; replaces the r40 intervals in the paper |
| 20b | `r56_height_vs_setting_check.py <E> <out>` (03) | r30 output | ratio against elevation; rain-shadow median without debatable gauges |
| 20c | `acq_chirp_v3_chpclim2_monthly.py clim`, then `chirp` (01) | CHC server | monthly CHPclim v2 and CHIRP v3 basin windows |
| 20d | via r29, with `GX_B=50000`: `r59_layers_and_elevation.py <PD>\layers_elevation_2026-12-25_B50000` | r30 output, step 20c | ratio by elevation band and at each construction step |
| 23–27 | `r60_manuscript_figures.py <out> [figure names]` (04) | r10, r10b, r25, r30, r31, r33, r34, r40, r57, r59 outputs; step 4 and polygons for Figures 1 and 4 | Figures 1–6 and S1–S3 |
| 28 | `r58_graphical_abstract_concise.py <E> <out>` (04) | r30, r34 outputs | graphical abstract |
| 29 | `r43_station_kmz.py <out>` (05) | step 9 | KMZ and `gauge_locations.csv` |
| 30 | `r61_build_manuscript_docx_links.py <in.md> <out.docx> --figs=<dir>` (05) | manuscript Markdown, figure PNGs | Word files |

To regenerate Figures 2, 3, 5, 6 and S1–S3 from the included summary tables only (no DHM data): `python -I scripts\04_figures\r60_manuscript_figures.py <out> Figure_2 Figure_3 Figure_5 Figure_6 Figure_S1 Figure_S2 Figure_S3`. For the graphical abstract run step 28.

## Software

Python 3.10.11 (Windows, 64-bit). Packages: `requirements.txt` (exact versions from the project's lock file of 2026-12-20). Install with `python -m pip install -r requirements.txt`.

## Limitations of this release

- `r17_chc_station_matching.py` also reads tables of the authors' earlier 16-station evaluation (`phase2a/station_master.csv`, `station_representativeness/station_representativeness_table.csv`) when it starts. The paper uses only its CHC-only output, which is included in `data/`. The earlier 16-station scripts are not part of this release; the comparison values from that evaluation in the supplement are quoted, not reproduced here.
- The conversion of figure PDFs to the TIFF files submitted to the journal was done outside these scripts.
- See `CHANGES_FROM_PROJECT_COPY.md` for the only edits made to the scripts (configurable data root).

## Licence

Code: MIT (see `LICENSE`). Data are subject to the terms of their providers (DHM; Climate Hazards Center, CC BY 4.0; HydroSHEDS).

## Citation

See `CITATION.cff`.


### Figure scripts (2026-12-25)

The submitted figures were made with r60 and the graphical abstract with r58. The older figure scripts (r36–r38, r41, r44, r47–r54) and r45, r46 and r55 are kept for reference only.
