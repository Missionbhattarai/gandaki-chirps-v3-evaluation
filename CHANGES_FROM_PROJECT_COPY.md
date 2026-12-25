# Changes from the project copy

Every script in `scripts/` is a copy of a script in the project folder `05_Scripts/` (path given below). The copies differ from the originals only in the
edits listed here. All edits are mechanical path changes: the hard-coded project root was replaced by the variable `GANDAKI_ROOT`, which is read from the
environment variable `GANDAKI_ROOT` and defaults to the repository folder `data/`. Where an original added the project folder `05_Scripts\phase2a` to
`sys.path` (to import `p2a_common.py`), the copy adds its own folder instead, because `p2a_common.py` sits next to it in `scripts/02_preprocessing_qc/`.
No computation, constant, threshold, seed or file name was changed. Line numbers refer to the original file. In the "original" lines below, the absolute project path is shown as `<PROJECT_ROOT>`. Scripts not listed below were copied byte-for-byte.

Every copy was checked to parse with `ast.parse` (Python 3.10).

## scripts/01_acquisition/acq_chirps_v3.py

Original: `05_Scripts/acquisition/acq_chirps_v3.py`

- line 6
  - original: `(new line inserted after line 6)`
  - copy: `import os as _gr_os; GANDAKI_ROOT = _gr_os.environ.get('GANDAKI_ROOT', _gr_os.path.normpath(_gr_os.path.join(_gr_os.path.dirname(_gr_os.path.abspath(__file__)), '..', '..', 'data')))  # code-release edit: configurable project root`
- line 14
  - original: `ROOT = r'<PROJECT_ROOT>'`
  - copy: `ROOT = GANDAKI_ROOT`

## scripts/02_preprocessing_qc/p2a_common.py

Original: `05_Scripts/phase2a/p2a_common.py`

- line 2
  - original: `(new line inserted after line 2)`
  - copy: `import os as _gr_os; GANDAKI_ROOT = _gr_os.environ.get('GANDAKI_ROOT', _gr_os.path.normpath(_gr_os.path.join(_gr_os.path.dirname(_gr_os.path.abspath(__file__)), '..', '..', 'data')))  # code-release edit: configurable project root`
- line 7
  - original: `ROOT = r'<PROJECT_ROOT>'`
  - copy: `ROOT = GANDAKI_ROOT`

## scripts/02_preprocessing_qc/d9_flow_model.py

Original: `05_Scripts/d9_topology/d9_flow_model.py`

- line 11
  - original: `(new line inserted after line 11)`
  - copy: `import os as _gr_os; GANDAKI_ROOT = _gr_os.environ.get('GANDAKI_ROOT', _gr_os.path.normpath(_gr_os.path.join(_gr_os.path.dirname(_gr_os.path.abspath(__file__)), '..', '..', 'data')))  # code-release edit: configurable project root`
- line 17
  - original: `sys.path.insert(0, r'<PROJECT_ROOT>\05_Scripts\phase2a')`
  - copy: `sys.path.insert(0, _gr_os.path.dirname(_gr_os.path.abspath(__file__)))`
- line 22
  - original: `REFCSV = r'<PROJECT_ROOT>\04_Processed_Data\d9_topology_verification\reference\dhm_published_station_list_2019_rows_in_study_window.csv'`
  - copy: `REFCSV = GANDAKI_ROOT + r'\04_Processed_Data\d9_topology_verification\reference\dhm_published_station_list_2019_rows_in_study_window.csv'`
- line 24
  - original: `RAW = r'<PROJECT_ROOT>\01_Raw_Data'`
  - copy: `RAW = GANDAKI_ROOT + r'\01_Raw_Data'`

## scripts/02_preprocessing_qc/r1_dem_band_areas_full.py

Original: `05_Scripts/roadmap_ready/r1_dem_band_areas_full.py`

- line 5
  - original: `(new line inserted after line 5)`
  - copy: `import os as _gr_os; GANDAKI_ROOT = _gr_os.environ.get('GANDAKI_ROOT', _gr_os.path.normpath(_gr_os.path.join(_gr_os.path.dirname(_gr_os.path.abspath(__file__)), '..', '..', 'data')))  # code-release edit: configurable project root`
- line 10
  - original: `sys.path.insert(0, r'<PROJECT_ROOT>\05_Scripts\phase2a')`
  - copy: `sys.path.insert(0, _gr_os.path.dirname(_gr_os.path.abspath(__file__)))`
- line 14
  - original: `DEM = r'<PROJECT_ROOT>\01_Raw_Data\05_Other_Data\gandaki_dem.tif'`
  - copy: `DEM = GANDAKI_ROOT + r'\01_Raw_Data\05_Other_Data\gandaki_dem.tif'`
- line 15
  - original: `P2C = r'<PROJECT_ROOT>\04_Processed_Data\phase2c\elevation_band_summary.csv'`
  - copy: `P2C = GANDAKI_ROOT + r'\04_Processed_Data\phase2c\elevation_band_summary.csv'`

## scripts/02_preprocessing_qc/r4_catchment_chirps_and_bands.py

Original: `05_Scripts/roadmap_ready/r4_catchment_chirps_and_bands.py`

- line 5
  - original: `(new line inserted after line 5)`
  - copy: `import os as _gr_os; GANDAKI_ROOT = _gr_os.environ.get('GANDAKI_ROOT', _gr_os.path.normpath(_gr_os.path.join(_gr_os.path.dirname(_gr_os.path.abspath(__file__)), '..', '..', 'data')))  # code-release edit: configurable project root`
- line 10
  - original: `P = r'<PROJECT_ROOT>'; CH = P + r'\01_Raw_Data\06_Public_Acquired\CHIRPS_v3_daily\rnl'`
  - copy: `P = GANDAKI_ROOT; CH = P + r'\01_Raw_Data\06_Public_Acquired\CHIRPS_v3_daily\rnl'`

## scripts/02_preprocessing_qc/r27_extract_dhm_1980_2022.py

Original: `05_Scripts/roadmap_ready/r27_extract_dhm_1980_2022.py`

- line 2
  - original: `(new line inserted after line 2)`
  - copy: `import os as _gr_os; GANDAKI_ROOT = _gr_os.environ.get('GANDAKI_ROOT', _gr_os.path.normpath(_gr_os.path.join(_gr_os.path.dirname(_gr_os.path.abspath(__file__)), '..', '..', 'data')))  # code-release edit: configurable project root`
- line 7
  - original: `SRC = r'<PROJECT_ROOT>\01_Raw_Data\01_DHM_Station_Data\DHM_PCP_1980_2022_Removed_610 (1).xlsx'`
  - copy: `SRC = GANDAKI_ROOT + r'\01_Raw_Data\01_DHM_Station_Data\DHM_PCP_1980_2022_Removed_610 (1).xlsx'`

## scripts/02_preprocessing_qc/r28_station_selection_expanded.py

Original: `05_Scripts/roadmap_ready/r28_station_selection_expanded.py`

- line 4
  - original: `(new line inserted after line 4)`
  - copy: `import os as _gr_os; GANDAKI_ROOT = _gr_os.environ.get('GANDAKI_ROOT', _gr_os.path.normpath(_gr_os.path.join(_gr_os.path.dirname(_gr_os.path.abspath(__file__)), '..', '..', 'data')))  # code-release edit: configurable project root`
- line 7
  - original: `sys.path.insert(0, r'<PROJECT_ROOT>\05_Scripts\phase2a')`
  - copy: `sys.path.insert(0, _gr_os.path.dirname(_gr_os.path.abspath(__file__)))`
- line 11
  - original: `P = r'<PROJECT_ROOT>'`
  - copy: `P = GANDAKI_ROOT`

## scripts/02_preprocessing_qc/r17_chc_station_matching.py

Original: `05_Scripts/roadmap_ready/r17_chc_station_matching.py`

- line 7
  - original: `(new line inserted after line 7)`
  - copy: `import os as _gr_os; GANDAKI_ROOT = _gr_os.environ.get('GANDAKI_ROOT', _gr_os.path.normpath(_gr_os.path.join(_gr_os.path.dirname(_gr_os.path.abspath(__file__)), '..', '..', 'data')))  # code-release edit: configurable project root`
- line 14
  - original: `P = r'<PROJECT_ROOT>'; CH = P + r'\01_Raw_Data\06_Public_Acquired\CHC_CHIRPSv3_station_lists'; PD = P + r'\04_Processed_Data'`
  - copy: `P = GANDAKI_ROOT; CH = P + r'\01_Raw_Data\06_Public_Acquired\CHC_CHIRPSv3_station_lists'; PD = P + r'\04_Processed_Data'`

## scripts/03_evaluation/precip_data_x.py

Original: `05_Scripts/roadmap_ready/precip_data_x.py`

- line 5
  - original: `(new line inserted after line 5)`
  - copy: `import os as _gr_os; GANDAKI_ROOT = _gr_os.environ.get('GANDAKI_ROOT', _gr_os.path.normpath(_gr_os.path.join(_gr_os.path.dirname(_gr_os.path.abspath(__file__)), '..', '..', 'data')))  # code-release edit: configurable project root`
- line 8
  - original: `P = r'<PROJECT_ROOT>'; CH = P + r'\01_Raw_Data\06_Public_Acquired\CHIRPS_v3_daily\rnl'; PD = P + r'\04_Processed_Data'`
  - copy: `P = GANDAKI_ROOT; CH = P + r'\01_Raw_Data\06_Public_Acquired\CHIRPS_v3_daily\rnl'; PD = P + r'\04_Processed_Data'`

## scripts/03_evaluation/r39_chc_match_all64_2011_2024.py

Original: `05_Scripts/roadmap_ready/r39_chc_match_all64_2011_2024.py`

- line 3
  - original: `(new line inserted after line 3)`
  - copy: `import os as _gr_os; GANDAKI_ROOT = _gr_os.environ.get('GANDAKI_ROOT', _gr_os.path.normpath(_gr_os.path.join(_gr_os.path.dirname(_gr_os.path.abspath(__file__)), '..', '..', 'data')))  # code-release edit: configurable project root`
- line 7
  - original: `P = r'<PROJECT_ROOT>'; OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)`
  - copy: `P = GANDAKI_ROOT; OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)`

## scripts/04_figures/r47_study_area_map_no_inset.py

Original: `05_Scripts/roadmap_ready/r47_study_area_map_no_inset.py`

- line 1
  - original: `(new line inserted after line 1)`
  - copy: `import os as _gr_os; GANDAKI_ROOT = _gr_os.environ.get('GANDAKI_ROOT', _gr_os.path.normpath(_gr_os.path.join(_gr_os.path.dirname(_gr_os.path.abspath(__file__)), '..', '..', 'data')))  # code-release edit: configurable project root`
- line 11
  - original: `P = r'<PROJECT_ROOT>'; OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)`
  - copy: `P = GANDAKI_ROOT; OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)`

## scripts/05_submission_assets/r43_station_kmz.py

Original: `05_Scripts/roadmap_ready/r43_station_kmz.py`

- line 2
  - original: `(new line inserted after line 2)`
  - copy: `import os as _gr_os; GANDAKI_ROOT = _gr_os.environ.get('GANDAKI_ROOT', _gr_os.path.normpath(_gr_os.path.join(_gr_os.path.dirname(_gr_os.path.abspath(__file__)), '..', '..', 'data')))  # code-release edit: configurable project root`
- line 6
  - original: `P = r'<PROJECT_ROOT>'; OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)`
  - copy: `P = GANDAKI_ROOT; OUT = os.path.abspath(sys.argv[1]); os.makedirs(OUT, exist_ok=False)`

## Unchanged copies

- scripts/02_preprocessing_qc/10_station_master.py (from `05_Scripts/phase2a/10_station_master.py`)
- scripts/02_preprocessing_qc/parse_dhm_station_list.py (from `05_Scripts/d9_topology/parse_dhm_station_list.py`)
- scripts/02_preprocessing_qc/chc_lists.py (from `05_Scripts/roadmap_ready/chc_lists.py`)
- scripts/03_evaluation/r29_run_expanded.py (from `05_Scripts/roadmap_ready/r29_run_expanded.py`)
- scripts/03_evaluation/eval_lib.py (from `05_Scripts/roadmap_ready/eval_lib.py`)
- scripts/03_evaluation/trend_lib.py (from `05_Scripts/roadmap_ready/trend_lib.py`)
- scripts/03_evaluation/r11_metric_unit_tests.py (from `05_Scripts/roadmap_ready/r11_metric_unit_tests.py`)
- scripts/03_evaluation/r10_precip_eval_v2.py (from `05_Scripts/roadmap_ready/r10_precip_eval_v2.py`)
- scripts/03_evaluation/r10b_bootstrap_v2.py (from `05_Scripts/roadmap_ready/r10b_bootstrap_v2.py`)
- scripts/03_evaluation/r19_dhm_precip_homogeneity_screening.py (from `05_Scripts/roadmap_ready/r19_dhm_precip_homogeneity_screening.py`)
- scripts/03_evaluation/r25_error_diagnosis.py (from `05_Scripts/roadmap_ready/r25_error_diagnosis.py`)
- scripts/03_evaluation/r30_gradient_compression.py (from `05_Scripts/roadmap_ready/r30_gradient_compression.py`)
- scripts/03_evaluation/r31_long_record_secondary.py (from `05_Scripts/roadmap_ready/r31_long_record_secondary.py`)
- scripts/03_evaluation/r33_robustness_checks.py (from `05_Scripts/roadmap_ready/r33_robustness_checks.py`)
- scripts/03_evaluation/r34_sat_vs_rnl_and_undercatch.py (from `05_Scripts/roadmap_ready/r34_sat_vs_rnl_and_undercatch.py`)
- scripts/03_evaluation/r40_referee_robustness.py (from `05_Scripts/roadmap_ready/r40_referee_robustness.py`)
- scripts/03_evaluation/r42_lag_daily_r_fix.py (from `05_Scripts/roadmap_ready/r42_lag_daily_r_fix.py`)
- scripts/04_figures/r36_station_metrics_figure.py (from `05_Scripts/roadmap_ready/r36_station_metrics_figure.py`)
- scripts/04_figures/r37_diagnosis_figure_64.py (from `05_Scripts/roadmap_ready/r37_diagnosis_figure_64.py`)
- scripts/04_figures/r41_rainshadow_figure.py (from `05_Scripts/roadmap_ready/r41_rainshadow_figure.py`)
- scripts/04_figures/r38_period_figure.py (from `05_Scripts/roadmap_ready/r38_period_figure.py`)
- scripts/04_figures/r44_graphical_abstract.py (from `05_Scripts/roadmap_ready/r44_graphical_abstract.py`)
- scripts/05_submission_assets/r45_md_to_docx.py (from `05_Scripts/roadmap_ready/r45_md_to_docx.py`)
- scripts/05_submission_assets/r46_embed_figures.py (from `05_Scripts/roadmap_ready/r46_embed_figures.py`)

## Raw-workbook filenames (p2a_common.py)
The project's raw DHM workbook filenames contained a personal name; in this copy they are replaced by generic names DHM_rainfall.xlsx, DHM_tmax.xlsx and DHM_tmin.xlsx. Rename the workbooks received from DHM accordingly before running the preprocessing scripts. No computation changed.


- 2026-12-24: added r48–r53 (font-size revision of the figure scripts); r48 has the same GANDAKI_ROOT edit as r47.
- 2026-12-25: added r54 (all figures; GANDAKI_ROOT edit, and gauge coordinates read from `data/metadata/figure_gauge_coordinates_76.csv`), r55, r56, r57 and r58 (byte-for-byte copies), and the summary tables they read.
- 2026-12-26: added r59 and r61 (unchanged copies), r60 (GANDAKI_ROOT edit and gauge coordinates as in r54), `acq_chirp_v3_chpclim2_monthly.py` (GANDAKI_ROOT edit) and the r59 summary tables; S. Thapa added as author.
