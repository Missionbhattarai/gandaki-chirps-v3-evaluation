# gandaki-chirps-v3-evaluation

Analysis code for the paper

> Bhattarai, M., Luitel, S., Rayamajhi, D. (2026). Rain-shadow overestimation by CHIRPS v3 in the central Himalaya: evaluation against 64 rain gauges in the Gandaki River Basin, Nepal. *Journal of Hydrology: Regional Studies* (submitted). DOI: to be added.

Repository: https://github.com/Missionbhattarai/gandaki-chirps-v3-evaluation

The code compares CHIRPS v3.0 daily precipitation (final, `rnl` variant; `sat` variant and the Legates–Willmott undercatch factors in post-hoc amendment A5) with Department of Hydrology and Meteorology (DHM) rain-gauge records at 64 in-basin gauges (plus 12 near-boundary gauges for sensitivity), 2011–2022, with a secondary 1981–2022 analysis at long-record gauges. It produces the statistics, tables and figures of the paper. The analysis followed a written protocol with amendments A1–A5; post-hoc analyses (A4, A5, r39, r40, r42) are labelled as such in the paper.

## Data

| Data | Source | In this repository? |
|---|---|---|
| DHM daily rain-gauge records, 1980–2022 (one workbook) | Department of Hydrology and Meteorology, Government of Nepal. **Not redistributable**: request the data from DHM. | No |
| Earlier DHM station workbooks (used only by `10_station_master.py` for the workbook coordinates of two stations, amendment A2) | DHM, as above | No |
| CHIRPS v3.0 daily final, `rnl` 1981–2022 and `sat` 2011–2022, basin window | Climate Hazards Center, UCSB, https://data.chc.ucsb.edu/products/CHIRPS/v3.0/ (CC BY 4.0). Download with `scripts/01_acquisition/acq_chirps_v3.py`, which reads only the basin window of each global GeoTIFF. | No |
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
- `data/04_Processed_Data/expanded_eval_2011_2022_2026-12-20/…` and `…/expanded_eval_1981_2022_secondary_2026-12-20/…`: per-gauge and network summary statistics (skill metrics with bootstrap intervals, period-mean annual totals and ratios, error-diagnosis terms, gradient estimators, lag-0/lag −1 daily r) with their `run_record.json` (seeds). These are the inputs of the figure scripts, so Figures 2–5 and the graphical abstract can be regenerated without DHM data.
- `data/04_Processed_Data/chc_station_list_matching_2026-12-09_all168/chc_stationsUsed_unique_stations_nepal_region.csv`: Nepal-region extract of the public CHC used-station lists (input to r31 and r39).
- `data/manifests/`: download URLs and SHA-256 checksums of the public files.

### Available from the corresponding author on request

Station selection table (`station_selection_all271.csv`, needed by r39, r43 and Fig. 1), DEM-derived grids (`grid_products.npz`), full r10 output tables, QC-flag tables, the hydrometric station metadata used for the context outlines in Fig. 1, and the written protocol with amendments. Daily and monthly DHM series can only be obtained from DHM.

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

| Step | Script (folder) | Main inputs | Output (folder name expected downstream) | Used in paper |
|---|---|---|---|---|
| 1 | `acq_chirps_v3.py run rnl 1981 2022`; `run sat 2011 2022` (01) | CHC server | `01_Raw_Data\06_Public_Acquired\CHIRPS_v3_daily\{rnl,sat}` | product data |
| 2 | manual download (see Data) | CHC, DHM web sites | LW factors, CHC station lists, DHM station list PDF | A5, §2.3, station coordinates |
| 3 | `parse_dhm_station_list.py <pdf> <csv>` (02) | Published Station List 2019 PDF | `<PD>\d9_topology_verification\reference\dhm_published_station_list_2019_rows_in_study_window.csv` | input to step 4 |
| 4 | `d9_flow_model.py 9 <PD>\d9_topology_verification\run_270m_fifo`; `d9_flow_model.py 3 …\run_090m_fifo` (02) | DEM, basin and Nepal polygons, step 3 | `grid_products.npz` (270 m and 90 m) | cell-mean elevations, DEM check, Fig. 1 |
| 5 | `r1_dem_band_areas_full.py <PD>\elevation_band_areas_full_dem` (02) | DEM, basin polygon | band areas | §2.1, Table 1 (band areas) |
| 6 | `r4_catchment_chirps_and_bands.py <PD>\d9_topology_verification\run_090m_fifo <PD>\catchment_climate_chirps_v3` (02) | step 4 (90 m), CHIRPS rnl | catchment band areas (read by r10) | none directly |
| 7 | `10_station_master.py` (02; writes `<PD>\phase2a`) | earlier DHM workbooks, basin polygon | `station_master.csv` | A2 workbook coordinates (2 stations) |
| 8 | `r27_extract_dhm_1980_2022.py <PD>\dhm_1980_2022_extract_2026-12-20` (02) | DHM 1980–2022 workbook | daily long table, station inventory | all gauge data |
| 9 | `r28_station_selection_expanded.py <step 8> <PD>\station_selection_expanded_2026-12-20` (02) | step 8, DHM list PDF, basin polygon, step 4, step 7 | `station_selection_all271.csv` | network, Tables 1, S1, S2 |
| 10 | `r17_chc_station_matching.py <PD>\chc_station_list_matching_2026-12-09_all168` (02) | CHC station lists (+ legacy tables, see Limitations) | `chc_stationsUsed_unique_stations_nepal_region.csv` (included) | input to r31, r39 |
| 11 | `r11_metric_unit_tests.py <log>` (03) | none | test log | checks `eval_lib.py` |
| 12 | via r29: `r10_precip_eval_v2.py <E>\r10_core` | steps 1, 5, 6, 8, 9 | station metrics, summaries, LOSO, sensitivity variants (incl. lag −1) | §4.2–4.3, Table 2, Table 3 |
| 13 | via r29: `r10b_bootstrap_v2.py <E>\r10b_bootstrap` | as above | year-block / stationary bootstrap intervals | Table 2, Fig. 2 |
| 14 | via r29: `r19_dhm_precip_homogeneity_screening.py <E>\r19_homogeneity_primary` | gauges | break screening flags | §3.7, Table S1 |
| 15 | via r29: `r25_error_diagnosis.py <E>\r25_diagnosis` | as step 12 | D1–D3 | §4.6, Table 3, Fig. 3 |
| 16 | via r29: `r30_gradient_compression.py <E>\r30_gradient` | as step 12 | D4-net slope, per-gauge mean annual totals | §4.4–4.5, Tables 3–4, Fig. 4 |
| 17 | via r29: `r33_robustness_checks.py <E>\r33_robustness` | as step 12 | P1–P3 (A4) | Table 3, Fig. 3b |
| 18 | via r29: `r34_sat_vs_rnl_and_undercatch.py <E>\r34_sat_vs_rnl_undercatch` | + CHIRPS sat, LW factors | A5 rnl vs sat, undercatch-adjusted ratios | §4.7, Tables 3 and 5 (its lag −1 output is superseded by r42) |
| 19 | via r29: `r40_referee_robustness.py <E>\r40_referee_robustness` | as step 12 | gradient estimators, leeward excess, close pairs, seasonal r | Table 3, Fig. 4 |
| 20 | via r29: `r42_lag_daily_r_fix.py <E>\r42_lag_fix` | + CHIRPS sat | daily r at lag 0 / lag −1, rnl and sat | §4.3, Tables 2 and 5 |
| 21 | `set GX_SET=long`, `set GX_PERIOD=1981-2022`; via r29: `r31_long_record_secondary.py <PD>\expanded_eval_1981_2022_secondary_2026-12-20`, and `r19_dhm_precip_homogeneity_screening.py …\r19_homogeneity_long` | as step 12, step 10 output | skill by period, representativeness, long-record break flags | §4.8, Fig. 5, Table S1 |
| 22 | `r39_chc_match_all64_2011_2024.py <PD>\chc_match_all64_2011_2024_2026-12-20` (03) | step 9, step 10 output | CHC proximity of the 64 gauges | §2.3, Table 1 |
| 23 | `r48_fig1_map_font7.py <out>` (04) | step 4, polygons, step 9, hydrometric station metadata | Figure 1 | Fig. 1 |
| 24 | `r49_fig2_font7.py <E> <out>` (04) | r10b, r30 outputs | Figure 2 | Fig. 2 |
| 25 | `r50_fig3_font7.py <E> <out>` (04) | r25, r30, r33 outputs | Figure 3 | Fig. 3 |
| 26 | `r51_fig4_font7.py <E> <out>` (04) | r30, r40 outputs | Figure 4 | Fig. 4 |
| 27 | `r52_fig5_font7.py <step 21 folder> <out>` (04) | r31 outputs | Figure 5 | Fig. 5 |
| 28 | `r53_graphical_abstract_font7.py <E> <out>` (04) | r30, r34 outputs | graphical abstract | graphical abstract |
| 29 | `r43_station_kmz.py <out>` (05) | step 9 | KMZ and `gauge_locations.csv` | supplementary KMZ |
| 30 | `r45_md_to_docx.py <in.md> <out.docx>`; `r46_embed_figures.py <docx> <figdir> <out.docx> <tmp>` (05) | manuscript Markdown, figure PDFs | Word files | submission formatting only |

To regenerate Figures 2–5 and the graphical abstract from the included summary tables only (no DHM data), run steps 24–28 with `<E>` = `data\04_Processed_Data\expanded_eval_2011_2022_2026-12-20` and the step 21 folder = `data\04_Processed_Data\expanded_eval_1981_2022_secondary_2026-12-20`.

## Software

Python 3.10.11 (Windows, 64-bit). Packages: `requirements.txt` (exact versions from the project's lock file of 2026-12-20). Install with `python -m pip install -r requirements.txt`.

## Limitations of this release

- `r17_chc_station_matching.py` also reads tables of the authors' earlier 16-station evaluation (`phase2a/station_master.csv`, `station_representativeness/station_representativeness_table.csv`) when it starts. The paper uses only its CHC-only output, which is included in `data/`. The earlier 16-station scripts are not part of this release; the paper's comparison values from that evaluation (Section 4.2, 4.4) are quoted, not reproduced here.
- The conversion of figure PDFs to the TIFF files submitted to the journal was done outside these scripts.
- See `CHANGES_FROM_PROJECT_COPY.md` for the only edits made to the scripts (configurable data root).

## Licence

Code: MIT (see `LICENSE`). Data are subject to the terms of their providers (DHM; Climate Hazards Center, CC BY 4.0; HydroSHEDS).

## Citation

See `CITATION.cff`.


### Figure scripts (2026-12-24)

The submitted figures were made with r48–r53, which are copies of r47, r36, r37, r41, r38 and r44 with all figure text raised to at least 7 pt and small layout changes (legend position, label offsets). The older scripts are kept in `scripts/04_figures/` for reference.
