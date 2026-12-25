# Data

Only derived results are here. There are no daily or monthly DHM values.

## `gauge_results.csv`

One row for each of the 64 gauges, 2011–2022.

| Column | Meaning |
|---|---|
| `side_of_crest` | windward or trans-Himalayan (rain shadow) |
| `qualifying_years` | years with data on at least 90% of days |
| `gauge_mm_per_year`, `chirps_mm_per_year` | mean annual total over the qualifying years |
| `chirps_gauge_ratio` | CHIRPS total divided by gauge total |
| `relative_bias_pct` | bias over all paired days |
| `daily_r_…` | daily correlation for `rnl` and `sat`, with the same CHIRPS date and with the previous one |
| `daily_kge_rnl`, `monthly_kge` | Kling–Gupta efficiency |
| `monthly_r`, `monthly_anomaly_r`, `annual_r` | correlation of monthly totals, of monthly totals without the seasonal cycle, and of annual totals |
| `wet_day_number_ratio_…` | number of wet days (1 mm or more), CHIRPS / gauge |
| `wet_day_amount_ratio_…` | mean rain per wet day, CHIRPS / gauge |

## Which table is behind what

Paths start at `04_Processed_Data/`. `E` is `evaluation_2011_2022`.

| In the paper | File |
|---|---|
| Table 1 | `contrast_checks/r63/contrast_runs.csv`, `E/r57_bootstrap_50000/`, `E/r34_sat_vs_rnl_undercatch/` |
| Table 2, Figure 3 | `E/r30_gradient/station_mean_annual_obs_vs_chirps.csv`, `E/r34_sat_vs_rnl_undercatch/A5_undercatch_by_station.csv` |
| Table 3, Figure 5 | `E/r10_core/`, `E/r10b_bootstrap/`, `E/r33_pentad_and_cell/`, `E/r40_slopes_and_gauge_pairs/` |
| Figure 4 | `layers_elevation/` |
| Figure 6 | `E/r34_sat_vs_rnl_undercatch/` |
| Table A.1 | `contrast_checks/r63/contrast_runs.csv` |
| Table A.2 | `contrast_checks/r63/contrast_by_year.csv`, `pentad_storm_year_checks/C_yearly_membership.csv` |
| Table A.3 | `contrast_checks/r63/pairing_by_station.csv`, `E/r42_lag_fix/` |
| Table A.4 | `pentad_storm_year_checks/B_storm_screen_daily.csv` |
| Comparison with 1981–2010 and 1991–2020 | `evaluation_1981_2022/`, `contrast_checks/r64/` |

In these files, `FR` is the ratio of wet-day numbers, `IR` the ratio of mean wet-day amounts, `leeward` or `lee` marks the rain-shadow gauges, and `lag0` and `lag-1` are the same and the previous CHIRPS date.

## Other folders

- `metadata/`: names, locations and elevations of the 64 gauges and the 12 gauges near the basin boundary (CSV and KMZ).
- `manifests/`: links and SHA-256 checksums of the public files that we downloaded.
