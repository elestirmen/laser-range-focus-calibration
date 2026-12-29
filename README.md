# Supplement S1 | Laser range constraints and focus calibration for nadir UAV photogrammetry without ground control

Ahmet Ertuğrul Arık, Cappadocia University

This archive supports the 24-block study. The primary outcome is the equally weighted root mean square of signed block medians relative to a photogrammetric reference. The reference shares imagery and positioning observations with the nadir solutions except for partial coverage of TERCOM from an earlier acquisition. There are no independent ground checkpoints.

The files are archived at Zenodo (https://doi.org/10.5281/zenodo.25755545) and are also available at https://github.com/elestirmen/laser-range-focus-calibration. The GitHub copy adds only licence, citation and repository files.

## Reproducing the reported comparisons

Unpack the archive and open a terminal in the directory containing this file. The numerical check uses Python, NumPy and pandas. Plotting also requires Matplotlib. The tested environment used Python 3.13.9, NumPy 2.3.5, pandas 2.3.3 and Matplotlib 3.10.6. No external data, network access, GIS software or repository access is needed for these three commands.

```
python -B verify.py
python -B figures.py output/figures output/inline
python -B graphical_abstract.py output
```

The first command prints recalculated statistics and ends with “Verified” when its assertions pass. The second writes five separate vector PDFs and, optionally, inline PNGs. The third plots the eight-block comparison and a schematic of the range observation. Colours encode the adjustment or flight group. Different PDF creation times can change binary file hashes without changing the plotted data.

| Comparison | N (m) | NL (m) | NLb (m) |
| --- | ---: | ---: | ---: |
| 16 development blocks | 0.742 | 0.277 | 0.091 |
| 8 later blocks | 0.915 | 0.288 | 0.093 |
| All 24 blocks | 0.804 | 0.281 | 0.091 |

N uses image measurements and PPP camera positions. NL adds raw ranges, and NLb multiplies the ranges by 0.999. All three estimate eight interior parameters. In two post hoc tests we fixed focal length at the value predicted from median LensPosition, estimated the other seven interior parameters and used no November ranges. The N fit uses the 16 development focal lengths obtained without ranges. The NLb fit uses the corresponding focal lengths obtained with calibrated ranges. Their November RMS values are 0.163 and 0.120 m, respectively. The 22.8% reduction from the NLb fit to current NLb uses the unrounded medians in fixed_focus.csv. These two solutions differ in both the use of current ranges and the treatment of focal length. Adding the current ranges while f stays at the NLb fit gives 0.116 m.

## Data guide

Files below are under data/. Values of dz are in metres, positive above the reference. The identifiers in blocks.csv link the primary tables. KT denotes Karlık-Tağar, MP Mustafapaşa and TC the TERCOM lines. D7 group combines flights 001, 002, 004 and 008. The suffix b identifies the segment retained after refocusing.

| Files | Scope and interpretation |
| --- | --- |
| blocks.csv, flight_geometry.csv | Tables 1 and 4. One row per block. Depth and spacing are in metres, GSD in centimetres, focal length and its formal SD in full-resolution pixels. Missing n_LRF_logged means no independently retained count in this extract. SO is smart oblique and TF is terrain following. Azimuth is clockwise from grid north. Overlap bounds use the 5th and 95th depth percentiles. |
| locations.npz | Figure 1. Mission positions in UTM 36N kilometres before final image selection. Keys g1-g7 are the seven groups in legend order, p1 and p3 are the profile flights, and ladder marks site A. |
| ladder.csv, profiles.csv, below_camera.csv | Table 2 and Figure 2. Fit the highest four ladder levels and then all six. In ladder.csv, r_m is the measured range and h_m the PPP camera height. The column level_m is the barometric height above take-off from the image metadata. It differs from PPP by about 2.7% in scale and serves only to group the images. In profiles.csv the dependent variable is reference distance minus measured range. The final two regression coefficients are minus the scale error and the coefficient of downward speed. The 17 development summaries include two TERCOM sections. |
| tercom.json, damsa2.json, mixed_g3.json, mixed_g4.json | Table 3 and the mixed-focus comparisons. In the mixed flights the named high-index segment comes first chronologically. The other key gives the lower-index segment. |
| groups/*.json, november.csv | Table 5. Selection records, file keys and block diagnostics. The rule yields 4070 of 4340 images. The records identify 266 images in small groups, four transient frames and no eligible P6 comparison. |
| screening.csv, offsets.npz, november_targets.csv, damsa_target.csv | Development rejections, November horizontal offsets, per-image inputs to the target diagnostic and the corresponding Damsa development summaries. The row index is zero-based within each block. P5 uses three-dimensional target distance and a smoothness screen. The range-image mask in bundle adjustment is different. A non-Normal reading is missing in offsets.npz. |
| points/t1.npz through t8.npz | Figure 4 and Section 5.5. Index by file_key, not by display order. Rows align the same tracks. Columns N, NL and NLb contain dz with NaN for ineligible points. The Boolean direct flags a track present in a range constraint. E and N_coord are NLb UTM coordinates in metres after subtraction of 660000 and 4260000 m, respectively. These shifts preserve the 100, 250 and 500 m grids. |
| point_checks.csv | Section 5.5. N, NL and NLb share 108154 eligible tracks. Excluding directly constrained tracks leaves 99235. The columns give the block medians for both sets in metres and the standard deviation of resampled NLb medians in millimetres at grid widths of 100, 250 and 500 m. |
| fixed_focus_N.csv, fixed_focus.csv | Tables 6 and 7. The files give the N fit and NLb fit, respectively. Each row reports the predicted focal length in full-resolution pixels and the signed block medians in metres. The common columns use tracks eligible in N, the indicated fixed-f adjustment and NLb (108148 for the N fit and 108162 for the NLb fit). Each RMS gives equal weight to the eight blocks. Match rows by id. |
| controls.csv | Tables 6 and 7. Eight solutions of the eight November blocks from code/controls.py, whose header defines the names in the solution column. NLb repeats the archived solution. The common columns use tracks eligible in the control, N and NLb. The last column is the standard deviation of adjusted minus PPP camera height. |
| camera_heights.csv | Section 5.5. Camera heights of N, NLb and Terra minus PPP in metres, one row per retained November image. E and N_coord are PPP positions with the same shifts as in points/. |
| covariance.csv, gimbal/*.json | Post hoc comparisons at fixed final observation masks and two fresh reconstructions with gimbal initialisation. The gimbal comparison changes both initialisation and the tracks admitted to adjustment. |
| urgup_*.json | Table 8. Multiply the half-resolution focal length and its standard deviation by two to report full-resolution pixels. |
| sim_*.json | Table 9. Each pair shares the perturbations. The last condition has only six pairs, with its own N summary. The RMSE in these files uses synthetic point coordinates. |

The resampling code uses seed 20261218, iterates in november.csv order and draws 1000 samples per grid size. The reported sample standard deviation measures sensitivity to spatial selection within an existing adjustment. It excludes common frame and reference errors. No confidence interval for absolute accuracy is implied.

## Licence

The Python code is available under the Apache License 2.0, reproduced in code/engine/LICENSE. The data and all other files are available under the Creative Commons Attribution 4.0 International licence (CC BY 4.0, https://creativecommons.org/licenses/by/4.0/). Please cite the article when using them.

## Timing of analyses and scope of the code

The original Turkish protocol in code/engine/kasim_sinamasi/PROTOKOL.md records the planned November analysis and results appended later. Table 5 of the manuscript gives its six criteria in English. This was an internal protocol after data acquisition. The seven SHA-256 prefixes are checked with LF line endings. These hashes identify the scripts and do not independently establish the date of the protocol. The model fit and thresholds use the 16 development blocks. All fixed-f adjustments, the other controls in Table 7, the camera height comparison, matched-track checks, spatial resampling, covariance check and the two gimbal reconstructions are exploratory additions.

The archive includes the relevant parts of the adjustment engine, the November workflow, the original protocol and tabular records under code/engine. The engine licence is reproduced in code/engine/LICENSE. The legacy code and some JSON field names are in Turkish. Common keys include kare (image count), ucus (flight), medyan (median), egim (slope), kesisim (intercept), bloklar (blocks), karma (mixed focus), sonuc (result), varyant (variant) and tekrar (repetition). The original engine uses NL_b-0.1pct for NLb.

Full reconstruction from images, simulation from the original geometry and rerunning the adjustments require additional files available from the corresponding author. These include the original photographs and trigger logs, PPP and aerial triangulation inputs, reference DSMs, initial observations, matches and converged arrays. No proprietary inputs are fetched by the numerical check. Precomputed fixed-focus, control, covariance and gimbal results are supplied for inspection. The numerical check does not re-estimate camera poses.

With the original November intermediate directory structure, the additional analyses can be run from this directory as follows. Replace NOVEMBER_ROOT with the folder containing g5, g6, g7 and kt. Use an empty directory for NEW_OUTPUT. Engine dependencies are listed in code/engine/requirements.txt. Raw processing settings are in gorevler.py, including LRF_UCUSLAR and LRF_KASIM. Use working copies for reprocessing.

```
python -B code/fixed_focus.py code/engine NOVEMBER_ROOT N > fixed_run_N.csv
python -B code/fixed_focus.py code/engine NOVEMBER_ROOT NLb > fixed_run_NLb.csv
python -B code/controls.py code/engine NOVEMBER_ROOT > controls_run.csv
python -B code/camera_heights.py NOVEMBER_ROOT > camera_heights_run.csv
python -B code/covariance.py code/engine NOVEMBER_ROOT > covariance_run.csv
python -B code/gimbal.py code/engine NOVEMBER_ROOT NEW_OUTPUT
python -B code/target_extract.py code/engine NOVEMBER_ROOT targets_run.csv
```

The third argument of fixed_focus.py selects the development calibration. The default is NLb. For both runs, the driver reads the archived November NLb solution only after the fixed-f adjustment, for comparison. The fixed-focus driver emits the original field names in Turkish. The English extract maps these fields by mission and block. The gimbal driver uses nadir feature positions and matched pairs, rebuilds tracks, applies uncorrected gimbal attitudes and uses the DSM only for scoring. A separate SHA256SUMS.txt covers every supplied file except the manifest itself.
