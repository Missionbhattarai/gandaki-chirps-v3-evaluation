# CHIRPS v3 in the Gandaki River Basin, Nepal

Code and result tables for the paper

> Bhattarai, M., Luitel, S., Rayamajhi, D., Thapa, S. How well does CHIRPS v3 capture the Himalayan rain shadow in Nepal's Gandaki River Basin? Manuscript prepared for *Journal of Hydrology: Regional Studies*.

We compare CHIRPS v3 precipitation with 64 rain gauges of Nepal's Department of Hydrology and Meteorology (DHM) for 2011–2022: 54 on the windward side of the main Himalayan crest and ten in the rain shadow.

## Main results

| | Gauges | CHIRPS v3 |
|---|---|---|
| Windward median (mm/yr) | 2,166 | 2,302 |
| Rain-shadow median (mm/yr) | 342 | 523 |
| Windward / rain shadow | 6.3 | 4.4 |

- CHIRPS gives about 70% of the wet-to-dry ratio seen at the gauges. The absolute difference is similar.
- Median correlation is 0.44 for daily and 0.88 for monthly totals (`rnl` version, same date).
- CHIRPS has 1.50 times as many wet days as the gauges in the `rnl` version and 1.34 times in `sat`.

## Where to look

| You want | Go to |
|---|---|
| Results for each gauge, one row per gauge | [`data/gauge_results.csv`](data/gauge_results.csv) |
| Gauge names and locations | [`data/metadata/`](data/metadata) (CSV and KMZ) |
| The table behind a figure or table in the paper | [`data/README.md`](data/README.md) |
| The code | [`scripts/`](scripts) |

## Redraw the figures

Figures 2, 4, 5 and 6 need only the files in this repository:

```
python -m pip install -r requirements.txt
python -I scripts/04_figures/make_figures.py figures Figure_2 Figure_4 Figure_5 Figure_6
```

Figures 1 and 3 also need the elevation grid and the boundary files (see below). The figures use the Arial font.

## Data that are not included

| Data | Where to get it |
|---|---|
| DHM daily rainfall, 1980–2022 | On request from the Department of Hydrology and Meteorology, Government of Nepal. We are not permitted to share it. |
| CHIRPS v3 daily (`rnl`, `sat`) | `scripts/01_acquisition/acq_chirps_v3.py` downloads the basin window from the [Climate Hazards Center](https://data.chc.ucsb.edu/products/CHIRPS/v3.0/) |
| CHPclim v2 and CHIRP v3, monthly | `scripts/01_acquisition/acq_chirp_v3_chpclim2_monthly.py` |
| Undercatch factors and CHIRPS station lists | Links and checksums in `data/manifests/` |
| DHM station list (PDF) | Link and checksum in `data/manifests/` |
| Elevation model | SRTM 1 arc-second (Farr et al., 2007, https://doi.org/10.1029/2005RG000183) |
| Basin boundary | HydroBASINS level 6 (https://www.hydrosheds.org), cut at the national border |
| National boundary of Nepal | Any boundary file; used for the map and the border cut |

## Run the full analysis

Put the inputs in the layout below. The root is the `data/` folder, or another folder set in the environment variable `GANDAKI_ROOT`. Paths use `os.path.join` so scripts run on Windows, macOS, and Linux.

```
data/
  01_Raw_Data/
    01_DHM_Station_Data/          DHM workbooks
    05_Other_Data/                gandaki_basin.shp, gandaki_dem.tif, Nepal_Boundary/Nepal.shp
    06_Public_Acquired/           CHIRPS, CHPclim, CHIRP, undercatch factors, station lists
  04_Processed_Data/              results, one folder per step
```

`<PD>` is `data/04_Processed_Data` and `<E>` is `<PD>/evaluation_2011_2022`. Scripts do not overwrite, so remove an existing output folder before running a step again. "r29 >" means: `python -I scripts/03_evaluation/r29_run_expanded.py <script> <output folder>`. Because the earlier `precip_data.py` module is not included, evaluation scripts that import `precip_data` must be launched through `r29_run_expanded.py` (which substitutes `precip_data_x.py`).

**Prepare the data (`scripts/02_preprocessing_qc`)**

| Step | Script | Output |
|---|---|---|
| 1 | `parse_dhm_station_list.py <pdf> <csv>` | hydrometric stations, used by step 2 |
| 2 | `d9_flow_model.py 9 <PD>/d9_topology_verification/run_270m_fifo`, then `d9_flow_model.py 3 <PD>/d9_topology_verification/run_090m_fifo` | elevation and river grids |
| 3 | `r1_dem_band_areas_full.py <PD>/elevation_band_areas_full_dem` | area by elevation band |
| 4 | `r4_catchment_chirps_and_bands.py <PD>/d9_topology_verification/run_090m_fifo <PD>/catchment_climate_chirps_v3` | catchment bands |
| 5 | `10_station_master.py` | station table from the earlier DHM workbooks |
| 6 | `r27_extract_dhm_1980_2022.py <PD>/dhm_1980_2022_extract` | daily gauge records |
| 7 | `r28_station_selection_expanded.py <PD>/dhm_1980_2022_extract <PD>/station_selection` | the 64 + 12 gauges |
| 8 | `r17_chc_station_matching.py <PD>/chc_station_lists` | CHIRPS station lists for Nepal (included) |

**Compare CHIRPS with the gauges (`scripts/03_evaluation`)**

| Step | Script | Used for |
|---|---|---|
| 9 | `r11_metric_unit_tests.py <log>` | tests of the metric functions |
| 10 | r29 > `r10_precip_eval_v2.py`, `r10b_bootstrap_v2.py` | correlation, bias, KGE and intervals |
| 11 | r29 > `r30_gradient_compression.py`, `r40_slopes_and_gauge_pairs.py`, `r57_bootstrap_more_resamples.py` | annual totals, ratios, slopes, gauge pairs |
| 12 | r29 > `r25_error_diagnosis.py`, `r34_sat_vs_rnl_and_undercatch.py`, `r42_lag_daily_r_fix.py` | wet days, `sat` against `rnl`, undercatch, date pairing (`r42` supersedes `r34`'s lag −1 daily `r`) |
| 13 | r29 > `r33_pentad_and_cell_checks.py`, `r19_dhm_precip_homogeneity_screening.py` | pentads, neighbouring cells, breaks in the records |
| 14 | r29 > `r59_layers_and_elevation.py`; `r56_height_vs_setting_check.py <E> <out>` | elevation bands, CHPclim and CHIRP |
| 15 | r29 > `r63_contrast_and_pairing.py`, `r65_yearly_and_blocks.py`, `r67_followups.py`, `r68_era5_fill_masks.py`, `r71_pentads_storms_years.py` | contrast across the crest and its sensitivity |
| 16 | r29 > `r64_matched_climatology.py`, with `GX_PERIOD=1991-2020` | comparison with 1991–2020 normals |
| 17 | r29 > `r31_long_record_secondary.py`, with `GX_SET=long` and `GX_PERIOD=1981-2022` | is 2011–2022 a typical period? |
| 18 | `r39_chc_match_all64_2011_2024.py <PD>/chc_match_64_gauges` | distance to CHIRPS input stations |

Set `GX_SET=primary` and `GX_PERIOD=2011-2022` unless the table says otherwise. Step 14 uses `GX_B=50000`. The output folder names expected by later steps are those in `data/04_Processed_Data`.

**Shared modules:** `p2a_common.py`, `chc_lists.py`, `eval_lib.py`, `trend_lib.py` and `precip_data_x.py` are imported by the scripts above. `precip_data_x.py` loads the data and applies the quality-control rules.

**Figures and map file:** `scripts/04_figures/make_figures.py` and `scripts/05_station_map/r43_station_kmz.py`.

The main evaluation rules were fixed before the 64-gauge results were examined. Analyses added later are listed in Appendix A of the paper. `r17_chc_station_matching.py` also reads two intermediate tables from the earlier 16-gauge subset that are not included; its output table is.

## Authors

- **Mission Bhattarai**
- **Somnath Luitel**
- **Dilip Rayamajhi**
- **Suraj Thapa**

## Licence and citation

Code: MIT ([`LICENSE`](LICENSE)). Data keep the terms of their providers. To cite this work, see [`CITATION.cff`](CITATION.cff).
