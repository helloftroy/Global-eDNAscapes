# Results: coverage project / Global eDNAscapes

Moved here from `biogoship_granite_kegg/RESULTS.md` on 2026-12-17: sections R106-R130, the coverage project's results,
unchanged and with their original numbers. New results continue from R131 in this file. Earlier R-numbers (R1-R105)
refer to the Bio-GO-SHIP paper's RESULTS.md in `biogoship_granite_kegg`; the copies of R106-R130 there are frozen.
Rule: every table, number and conclusion shown in chat also goes here, with exact values.

## R106. Does prediction error grow with distance from the sampled embedding space? (2026-12-02; next-paper groundwork)

**Question (user).** Bio-GO-SHIP samples cover only part of the ocean's Granite embedding space; does error grow with
distance from what was sampled? If so, a coverage map of the ocean in embedding space is also a reliability map and
says where to sample next. Part 1 (here) uses existing embeddings. Part 2 (ocean-wide reference draw) needs new tiles:
CLUSTER.md X8, sites from `scripts/build_ocean_reference.py`.

**Setup** (`scripts/coverage_error.py`; outputs `data/results/coverage/{tile_distance_error.csv, summary.txt}`).
- Distance of a tile to the training set = mean Euclidean distance to its 5 nearest training tiles (k = 1 also run), in
  three spaces: `raw32` (the 32 Granite PCs the models use), `raw512` (standardised 512-d embedding), and `bio` (the
  predicted joint k = 8 state fractions, i.e. the PC directions the state ridge actually uses; fitted on the same
  training set).
- Error per tile: states = Σ over 8 states of (obs − pred)²; KO = mean over 3,933 KO CLR columns of (obs − pred)².
- Bio-GO-SHIP: leave one cruise out (training = other 12 cruises). External sets: Bio-GO-SHIP model alone (n = 0),
  training = all 1,215 Bio-GO-SHIP tiles.
- Control for "far = merely unusual": partial Spearman of kNN distance vs error given the distance from the training
  centroid in the same space.

**Bio-GO-SHIP, leave one cruise out (1,215 tiles): Spearman ρ of distance vs error.**

| Distance | Error | ρ pooled | ρ within cruise (median) | cruises with ρ > 0 | ρ over 13 cruise means |
|---|---|---:|---:|---:|---:|
| raw32 | states | 0.457 | 0.241 | 8 | 0.170 |
| raw32 | KO | 0.258 | 0.085 | 9 | 0.044 |
| raw512 | states | 0.460 | 0.258 | 8 | 0.253 |
| raw512 | KO | 0.254 | 0.081 | 9 | 0.044 |
| bio | states | 0.567 | 0.178 | 13 | 0.824 |
| bio | KO | 0.410 | 0.345 | 11 | 0.632 |
| raw32, k = 1 | states | 0.424 | 0.230 | 9 | 0.412 |
| raw32, k = 1 | KO | 0.251 | 0.105 | 9 | 0.352 |
| bio, k = 1 | states | 0.504 | 0.200 | 13 | 0.813 |
| bio, k = 1 | KO | 0.370 | 0.314 | 12 | 0.676 |

Median error by distance quintile (pooled Bio-GO-SHIP):

| Quintile | raw32 distance | states err | KO err | bio distance | states err | KO err |
|---|---:|---:|---:|---:|---:|---:|
| Q1 | 4.574 | 0.0235 | 0.321 | 0.0313 | 0.0196 | 0.272 |
| Q2 | 6.031 | 0.0277 | 0.394 | 0.0418 | 0.0240 | 0.338 |
| Q3 | 7.449 | 0.0309 | 0.426 | 0.0540 | 0.0380 | 0.439 |
| Q4 | 9.503 | 0.0722 | 0.519 | 0.0712 | 0.0746 | 0.558 |
| Q5 | 12.304 | 0.0894 | 0.560 | 0.1043 | 0.0943 | 0.636 |

Cruise means (distance to the other 12 cruises; raw32, bio, states err, KO err): I08S-2024 6.23, 0.051, 0.039, 0.318;
P02-2022 6.59, 0.055, 0.062, 0.236; HLY2202-2022 6.87, 0.090, 0.107, 1.161; P18 6.95, 0.058, 0.058, 0.773; I07N 7.20,
0.048, 0.040, 0.440; I09N 7.24, 0.049, 0.022, 0.761; AMT28 7.32, 0.056, 0.065, 0.432; C13.5/A13.5 7.33, 0.062, 0.046,
0.533; A13.5-2024 7.44, 0.057, 0.038, 0.334; GOMECC4 9.22, 0.064, 0.064, 0.575; I09N-2025 9.31, 0.044, 0.021, 0.158;
A16N-2023 9.64, 0.074, 0.103, 0.746; I05-2023 11.33, 0.082, 0.259, 0.649.

**External sets (Bio-GO-SHIP model alone), medians:**

| Set | n | raw32 | raw512 | bio | states err | KO err | % of BGS held-out tiles closer than the set's median (raw32 / bio) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Bio-GO-SHIP (cruise out) | 1,215 | 7.449 | 8.226 | 0.0540 | 0.042 | 0.456 | 50 / 50 |
| Tara Pacific | 79 | 5.964 | 6.673 | 0.0421 | 0.040 | 0.309 | 29 / 30 |
| JGI other sites | 9 | 9.508 | 11.469 | 0.1104 | 0.347 | 1.973 | 70 / 92 |
| EMO BON | 63 | 12.371 | 14.376 | 0.1142 | 0.309 | 1.641 | 90 / 94 |
| Monterey Bay | 38 | 9.529 | 10.620 | 0.1020 | 0.643 | 1.636 | 70 / 89 |

External rows pooled (n = 189), ρ distance vs error (states / KO): raw32 0.518 / 0.667; raw512 0.515 / 0.664; bio
0.638 / 0.699; raw32 k = 1 0.456 / 0.615; bio k = 1 0.570 / 0.637. Within a set (states/KO): raw32 EMO BON −0.02/0.18,
JGI other 0.47/0.38, Monterey 0.54/0.62, Tara 0.02/0.45; bio EMO BON 0.10/0.16, JGI other 0.18/0.10, Monterey
−0.23/−0.13, Tara 0.07/0.36.

raw32 vs bio distance, Spearman ρ: Bio-GO-SHIP 0.688, external 0.777.

**Coverage, not extremeness.** Partial ρ (kNN distance vs error | distance from training centroid), Bio-GO-SHIP |
external pooled:

| Space | Error | ρ(d, err) | ρ(centroid, err) | ρ(d, centroid) | partial (BGS) | partial (external) |
|---|---|---:|---:|---:|---:|---:|
| raw32 | states | 0.457 | 0.337 | 0.160 | 0.434 | 0.377 |
| raw32 | KO | 0.258 | 0.318 | 0.160 | 0.222 | 0.587 |
| bio | states | 0.567 | 0.056 | 0.047 | 0.565 | 0.624 |
| bio | KO | 0.410 | 0.256 | 0.047 | 0.412 | 0.695 |

**Reading.**
- **The hypothesis holds.** Error rises steadily with distance to the nearest sampled tiles: in Bio-GO-SHIP the
  farthest fifth of tiles has 3.8–4.8× the state error and 1.7–2.3× the KO error of the nearest fifth. It is a
  coverage effect, not "far tiles are unusual": controlling for distance from the training centroid leaves the
  partial ρ almost unchanged (bio, states: 0.567 → 0.565).
- **The biology-weighted space is the better reliability measure.** Distance in the predicted-state space ranks
  whole cruises by error (ρ 0.82 for states, 0.63 for KOs over 13 cruise means) where raw-embedding distance does not
  (0.17–0.25 and 0.04). Example: I09N-2025 is far from the others in raw space (9.31, 3rd farthest) but close in bio
  space (0.044) and has the lowest errors; HLY2202-2022 is the reverse (raw 6.87, bio 0.090; KO error 1.16, the
  highest). So part of the raw-embedding spread is not biologically relevant, as cautioned; the bio space is the one
  to use for sampling design.
- **External sets fall where expected.** Tara Pacific sits inside the training cloud (its median tile is closer than
  70% of Bio-GO-SHIP's own held-out tiles) and has Bio-GO-SHIP-level error; EMO BON, Monterey Bay and the other JGI
  sites are beyond 89–94% of Bio-GO-SHIP held-out tiles in bio space and have 7–15× the state error.
- **Caveat.** Within single external sets the bio-space relation is weak or negative (Monterey −0.23): their error is
  dominated by a set-wide level offset (R95, R103), which distance cannot rank within a set. Across sets and across
  Bio-GO-SHIP cruises it works.
- **Next (part 2, needs X8):** embed the 6,000-point reference draw; cluster reference tiles (k-means on the 32 PCs and
  in bio space, 20–50 clusters); per cluster, share of ocean area (cloud-corrected by each point's clear-overpass
  rate) vs share of Bio-GO-SHIP tiles; map undersampled clusters by place and month; and the per-point clear rate
  as a separate map of what the 80%-clear rule cannot see.

**R106 addendum (2026-12-02): figure, same-distance comparison, correction on cruise ranking.**
Figure `figures/output/coverage_error.png/pdf` (`scripts/coverage_error_figure.py`, not a paper figure): per-tile
RMSE of the 8 state fractions, sqrt(Σ(obs − pred)² / 8), against (a) bio distance and (b) raw distance on the full
standardised 512-d embedding; colour by dataset; black line = Bio-GO-SHIP median in 10 distance bins.
- Spearman ρ, all 1,404 tiles pooled, RMSE vs distance: bio 0.609, raw512 0.503.
- Bio-GO-SHIP median RMSE by distance quintile: bio 0.050, 0.055, 0.069, 0.097, 0.109; raw512 0.054, 0.059, 0.062,
  0.098, 0.105.
- **Dataset vs distance.** At the same distance the external sets sit above Bio-GO-SHIP. Bio distance 0.07–0.15,
  median RMSE (n): Bio-GO-SHIP 0.105 (363), Tara 0.090 (8), EMO BON 0.197 (41), JGI other 0.208 (5), Monterey 0.277 (37).
  Raw512 distance 9–14: Bio-GO-SHIP 0.104 (427), Tara 0.076 (18), EMO BON 0.190 (27), JGI other 0.208 (7), Monterey
  0.290 (33). So distance explains part of the external error (they sit at the far end of the Bio-GO-SHIP trend), and
  the rest (about 2–3× at equal distance) is the set-level offset of R95 / R103.
- **Correction on cruise ranking.** The ρ over 13 cruise means (bio 0.82) mixes tiles at very different distances
  within each cruise and is not a clean test; the user pointed this out. The tile-level and within-cruise numbers are
  the ones to use. Within cruises (median over 13), states: bio 0.178 (positive in 13 of 13), raw512 0.258 (8 of 13),
  raw32 0.241 (8 of 13); KO: bio 0.345 (11 of 13), raw512 0.081 (9 of 13). So within a cruise bio distance is the more
  consistent predictor and much better for KOs; for states raw distance has the higher median but fails in 5 cruises.

## R107. Is the extra external error at equal distance the dataset's mean offset? (2026-12-02; next-paper groundwork)

Question (the user's): in R106, at a given bio or raw distance, Monterey Bay and EMO BON tiles have more error than
Bio-GO-SHIP tiles. Is that the dataset's technical offset? Test: remove each dataset's mean offset (the Figure 4c
calibration) and replot. Script `scripts/coverage_offset.py` (results `data/results/coverage/{tile_distance_error_offset.csv,
summary_offset.txt}`); figure `scripts/coverage_offset_figure.py` → `figures/output/coverage_error_offset.png/pdf`
(a, b as R106; c, d after offset removal).

What is computed. Same models, tiles and distances as R106. Offset = mean residual (observed − predicted) of the
dataset's other rows, leave one date out so no tile calibrates itself. Groups as in Fig 4c: Tara, Monterey Bay and JGI
other sites one group each, EMO BON per size fraction. Bio-GO-SHIP gets the same treatment: the held-out cruise's own
mean residual from its other tiles (leave one tile out), so both sides are calibrated alike. Distances do not change.
One EMO BON row (fraction "unknown", no other date) has no offset and is dropped (EMO BON 62 rows).

**Median error per set, before → after offset removal** (in-sample offset, own row included, in brackets):

| Set | n | State RMSE | KO MSE |
|---|---|---|---|
| Bio-GO-SHIP (cruise offset) | 1,215 | 0.0725 → 0.0611 (0.0604) | 0.456 → 0.383 (0.374) |
| Tara Pacific | 79 | 0.0705 → 0.0659 (0.0651) | 0.309 → 0.173 (0.169) |
| JGI other sites | 9 | 0.208 → 0.0845 (0.0751) | 1.973 → 0.699 (0.553) |
| EMO BON | 62 | 0.197 → 0.130 (0.126) | 1.618 → 1.047 (0.980) |
| Monterey Bay | 38 | 0.284 → 0.0653 (0.0636) | 1.636 → 0.366 (0.347) |

**Same-distance windows, median state RMSE before → after (n):** bio 0.07–0.15: Bio-GO-SHIP 0.105 → 0.080 (363),
Tara 0.090 → 0.086 (8), JGI other 0.208 → 0.106 (5), EMO BON 0.197 → 0.128 (41), Monterey 0.277 → 0.065 (37).
Raw512 9–16: Bio-GO-SHIP 0.099 → 0.076 (487), Tara 0.076 → 0.064 (18), JGI other 0.211 → 0.095 (8), EMO BON 0.201 →
0.130 (40), Monterey 0.302 → 0.065 (35). KO (bio window): Bio-GO-SHIP 0.584 → 0.487, Tara 0.413 → 0.431, JGI other
2.269 → 0.699, EMO BON 1.565 → 0.999, Monterey 1.456 → 0.361.

**Error relative to Bio-GO-SHIP at the same distance** (tile error / Bio-GO-SHIP median error in that distance decile,
same calibration on both sides; median per set; tiles past the last decile use it):

| Distance, error | Tara | JGI other | EMO BON | Monterey |
|---|---|---|---|---|
| bio, states: raw → offset removed | 0.92 → 1.22 | 1.97 → 1.10 | 1.86 → 1.64 | 2.68 → 0.78 |
| bio, KO | 0.87 → 0.56 | 2.72 → 1.31 | 2.31 → 1.85 | 2.54 → 0.64 |
| raw512, states | 0.93 → 1.24 | 1.87 → 1.31 | 2.09 → 1.68 | 2.74 → 0.87 |
| raw512, KO | 0.87 → 0.54 | 3.36 → 1.60 | 3.03 → 2.39 | 3.05 → 0.85 |

**Distance vs error after offset removal** (Spearman ρ; before in brackets): bio, states: pooled 0.475 (0.609);
Bio-GO-SHIP within-cruise median 0.279 (0.178); within set EMO BON 0.19 (0.14), JGI other 0.08 (0.18), Monterey 0.03
(−0.23), Tara 0.10 (0.07). Bio, KO: pooled 0.428 (0.491); within cruise 0.321 (0.345); EMO BON 0.34 (0.18), JGI other
0.53 (0.10), Monterey 0.20 (−0.13), Tara 0.50 (0.36). Raw512, states: pooled 0.424 (0.503); within cruise 0.197 (0.258);
EMO BON 0.14 (−0.04), JGI other 0.30 (0.70), Monterey 0.12 (0.52), Tara 0.08 (0.05). Raw512, KO: pooled 0.313 (0.350);
within cruise 0.161 (0.081); EMO BON 0.28 (0.14), JGI other 0.42 (0.60), Monterey 0.29 (0.62), Tara 0.61 (0.42).

**What the offset is made of** (mean observed − predicted state fraction per set; Bio-GO-SHIP: mean absolute cruise
offset; c6, c7, c8 are the coastal states the external sets add to the joint fit):

| | c1 | c2 | c3 | c4 | c5 | c6 | c7 | c8 | Σ\|.\| |
|---|---|---|---|---|---|---|---|---|---|
| Bio-GO-SHIP \|cruise\| | 0.034 | 0.023 | 0.071 | 0.037 | 0.042 | 0.023 | 0.044 | 0.014 | 0.289 |
| Tara Pacific | −0.033 | 0.017 | 0.046 | 0.017 | −0.039 | −0.013 | 0.006 | −0.001 | 0.173 |
| JGI other sites | −0.042 | −0.036 | 0.014 | −0.080 | −0.008 | 0.043 | −0.153 | 0.402 | 0.779 |
| EMO BON | −0.020 | −0.034 | 0.001 | −0.147 | −0.045 | 0.265 | −0.130 | 0.227 | 0.869 |
| Monterey Bay | −0.016 | −0.104 | −0.125 | −0.087 | −0.048 | −0.071 | −0.138 | 0.729 | 1.317 |

**EMO BON, offset per station × fraction** (as Fig 4c's per-station designs) instead of per fraction: 60 of 63 rows
have one; median state RMSE 0.0896 (same rows: no offset 0.1965, per-fraction offset 0.1301).

Conclusions.
- The extra error at equal distance is mostly a set-level constant. After the mean offset is removed, Monterey Bay
  falls to or below the Bio-GO-SHIP curve (0.78× at equal bio distance) and JGI other sites to 1.1×. Tara, already on
  the curve, stays near it (1.22×, n small in the window).
- **The offset is not shown to be technical.** For Monterey Bay it is almost all the upwelling Roseobacter state c8
  (+0.73 of Σ 1.32), which is barely in Bio-GO-SHIP; for EMO BON, mostly c6 (+0.27) and c8 (+0.23). A mean offset
  absorbs community missing from training just as it absorbs a technical bias, and for one station (Monterey) the
  two are the same constant. Together with R103 (matching depth and read length moves the offsets by −10% to +4%),
  the evidence points to missing community, not sequencing, as the main part. That matches the user's point that
  8 states from 4 datasets cannot cover the ocean: distance in a bio space built from these states cannot see states
  that are not in it.
- EMO BON keeps 1.6× after a dataset offset but drops to 0.090 with a per-station offset: its extra error is
  station-specific (each station has its own community), not one shift for the dataset. A uniform technical bias
  would be removed by the dataset offset.
- Distance still ranks error inside Bio-GO-SHIP after calibration (bio, states: within-cruise ρ 0.279, up from 0.178),
  so the coverage signal survives. Within external sets, offset removal makes most ρ positive but small for states
  (0.03–0.19); larger for KOs (0.20–0.53).
- For sampling design: distance predicts error only within the community types already sampled. A new region with a
  state not in training shows up as an offset that no embedding distance predicts, so the coverage map needs a
  separate check for "unknown community" (next: a classifier of in-distribution vs not, instead of a line).

## R108. Error classifier: can distance and novelty flag high-error tiles in a dataset never seen? (2026-12-02; next-paper groundwork)

The user's idea (first of two classifiers; the second, a domain classifier Bio-GO-SHIP vs ocean reference, is written as
`scripts/coverage_domain.py` and waits for X8). Script `scripts/coverage_error_classifier.py`; results
`data/results/coverage/{error_classifier_auc.csv, error_classifier_predictions.csv, summary_error_classifier.txt}`.

What is computed. Rows: the 1,404 tiles / rows of R106–R107 (1,403 in the offset-removed versions).
- Features (log, standardised inside each training fold): d_bio and d_raw512 (R106), and **novelty** = reconstruction
  error of the tile's standardised 512-d embedding from the training tiles' first 32 PCs (scaler and PCA fitted on the
  training tiles only: the other 12 cruises for a Bio-GO-SHIP tile, all Bio-GO-SHIP for an external tile), mean squared
  over the 512 dimensions.
- Label: high error = above the Bio-GO-SHIP leave-cruise-out 75th percentile of the same error version: states RMSE
  0.1066 (offset removed 0.0833); KO MSE 0.7044 (offset removed 0.5958).
- Logistic regression (C = 1), **leave one unit out**: unit = one Bio-GO-SHIP cruise or one whole external set, so the
  model never sees the dataset it scores and cannot learn "this is EMO BON".
- AUC within each held-out unit (needs ≥ 3 rows of each class), median over Bio-GO-SHIP cruises; pooled AUC over all
  held-out predictions and over external rows only. "No fit" = AUC of the raw feature, no model.

Novelty, median per set: Bio-GO-SHIP 0.024, Tara 0.018, JGI other 0.060, EMO BON 0.094, Monterey 0.053.

Observed high-error share per set (Bio-GO-SHIP / Tara / JGI other / EMO BON / Monterey): states 0.25 / 0.11 / 0.89 /
0.92 / 1.00; states offset removed 0.25 / 0.28 / 0.56 / 0.94 / 0.24; KO 0.25 / 0.05 / 0.89 / 0.83 / 0.84; KO offset
removed 0.25 / 0.05 / 0.78 / 0.77 / 0.18.

**AUC, state error** (BGS = median within-cruise AUC, 10–11 cruises scored; JGI other n = 9 and Monterey before offset
removal have too few of one class):

| Features | BGS within cruise | Tara | EMO BON | Monterey | Pooled all | Pooled external | No fit, pooled |
|---|---|---|---|---|---|---|---|
| *raw error* | | | | | | | |
| d_bio | 0.630 | 0.563 | 0.809 | – | 0.786 | 0.905 | 0.815 |
| d_raw512 | 0.518 | 0.538 | 0.340 | – | 0.721 | 0.809 | 0.763 |
| novelty | 0.603 | 0.594 | 0.278 | – | 0.747 | 0.828 | 0.781 |
| d_bio + d_raw512 | 0.607 | 0.559 | 0.767 | – | 0.782 | 0.898 | |
| all three | 0.630 | 0.586 | 0.667 | – | 0.788 | 0.893 | |
| *offset removed* | | | | | | | |
| d_bio | 0.652 | 0.604 | 0.504 | 0.525 | 0.722 | 0.682 | 0.741 |
| d_raw512 | 0.579 | 0.550 | 0.565 | 0.598 | 0.691 | 0.730 | 0.713 |
| novelty | 0.649 | 0.592 | 0.599 | 0.594 | 0.689 | 0.712 | 0.711 |
| d_bio + d_raw512 | 0.638 | 0.584 | 0.500 | 0.544 | 0.724 | 0.691 | |
| all three | 0.673 | 0.595 | 0.530 | 0.579 | 0.725 | 0.685 | |

JGI other sites (offset removed, n = 9): d_bio 0.45, d_raw512 0.60, novelty 0.70, all three 0.40.
Mean logistic coefficients (standardised log features), all three: raw states [d_bio 1.18, d_raw512 −0.26, novelty
0.58]; offset removed [0.75, −0.07, 0.37].

**AUC, KO error:**

| Features | BGS within cruise | Tara | EMO BON | Monterey | Pooled all | Pooled external | No fit, pooled |
|---|---|---|---|---|---|---|---|
| *raw error* | | | | | | | |
| d_bio | 0.613 | 0.760 | 0.606 | 0.404 | 0.713 | 0.864 | 0.730 |
| d_raw512 | 0.521 | 0.847 | 0.499 | 0.747 | 0.606 | 0.798 | 0.649 |
| novelty | 0.544 | 0.753 | 0.485 | 0.685 | 0.649 | 0.823 | 0.679 |
| d_bio + d_raw512 | 0.605 | 0.720 | 0.597 | 0.326 | 0.706 | 0.855 | |
| all three | 0.599 | 0.640 | 0.571 | 0.404 | 0.716 | 0.850 | |
| *offset removed* | | | | | | | |
| d_bio | 0.640 | 0.760 | 0.781 | 0.440 | 0.669 | 0.812 | 0.692 |
| d_raw512 | 0.571 | 0.847 | 0.596 | 0.684 | 0.560 | 0.758 | 0.616 |
| novelty | 0.576 | 0.753 | 0.548 | 0.694 | 0.572 | 0.731 | 0.621 |
| d_bio + d_raw512 | 0.637 | 0.710 | 0.769 | 0.399 | 0.660 | 0.790 | |
| all three | 0.646 | 0.660 | 0.772 | 0.454 | 0.659 | 0.779 | |

Mean predicted P(high), "all three", vs observed share (BGS / Tara / JGI other / EMO BON / Monterey): states raw
0.26 / 0.19 / 0.68 / 0.67 / 0.59 (observed 0.25 / 0.11 / 0.89 / 0.92 / 1.00); states offset removed 0.26 / 0.19 /
0.56 / 0.54 / 0.54 (observed 0.25 / 0.28 / 0.56 / 0.94 / 0.24); KO raw 0.26 / 0.24 / 0.58 / 0.52 / 0.51; KO offset
removed 0.25 / 0.22 / 0.48 / 0.41 / 0.47.

Conclusions.
- **Set level: yes.** With whole datasets held out, the classifier ranks external rows well before offset removal
  (pooled external AUC 0.89–0.91 for states) and puts more risk on the unfamiliar sets (mean P(high) 0.54–0.68 vs 0.19
  for Tara and 0.26 for Bio-GO-SHIP). It flags the right datasets but under-calls how bad they are (observed 0.89–1.00).
- **Tile level, within one dataset: weak.** Within-cruise AUC 0.60–0.67; within external sets mostly 0.5–0.6 after
  offset removal (EMO BON KO 0.78 with d_bio is the exception). Distance and novelty say which water is unfamiliar,
  not which tile in a familiar set will be wrong.
- **A classifier is not better than d_bio alone.** d_bio, unfitted, gives the best or near-best pooled AUC in every
  version (states 0.815 raw, 0.741 offset removed). Combining features does not help (all three ≈ d_bio), and raw
  distance gets a negative weight once d_bio is in. Novelty is the second-best single feature and the only one that
  does not depend on the 8 states (relevant where new states exist), but within EMO BON it runs the wrong way for raw
  state error (AUC 0.28).
- **The classifier cannot tell Monterey from EMO BON.** After offset removal it gives both P(high) ≈ 0.54, but
  Monterey's observed share is 0.24 and EMO BON's 0.94 (R107: Monterey's extra error is one constant, EMO BON's is per
  station). Unfamiliarity in the embedding does not say whether one local calibration would fix the error.
- For the coverage map: use d_bio (and novelty as a check for states not in the 8) as the score; a fitted error
  classifier adds calibration (a probability) but not ranking. The domain classifier is the next test once X8 is back.

## R109. Method note: ocean reference tiles switch to all-OSTIA SST, no SLSTR download (2026-12-02; coverage project)

The user's instruction: SLSTR SST takes long to download and is often missing, so the reference draw (X8) skips it and
fills SST from OSTIA, as in prior work; SST must never be left empty, because Granite without temperature gives badly
shifted embeddings (blank SST costs 0.15–0.2 R², R11/R12).
- `fill_sst_l4.py --ostia-only`: every pixel = OSTIA L4 + −0.142 K (`--default-offset-k`). The offset is the median
  daytime SLSTR − OSTIA over paired tiles: Bio-GO-SHIP original cruises −0.142 K (2,642 paired tiles, IQR −0.35 to
  0.05), FAIRe cruises −0.142 (4,001; −0.37 to 0.06), Tara −0.074 (143), EMO BON −0.168 (329), JGI +0.145 (89).
  With SST normalised by several kelvin, the spread of these offsets is small next to the signal.
- Two bugs fixed that would have hit an SLSTR-free run: the fallback offset was the median over paired tiles, NaN when
  there are none, which would have left the SST channel empty; and the offset summary print crashed on an empty
  table. Tested with stubbed OSTIA on two Bio-GO-SHIP tiles (one as cut with `--no-sst`): normal mode unchanged; a
  manifest with no SLSTR now gets the default offset; `--ostia-only` gives every tile OSTIA − 0.142 K, no NaN.
- `cluster/external_tiles.sbatch` takes `NO_SST=1 OSTIA_ONLY=1` (X8 resubmission). Matching all-OSTIA control of the
  Bio-GO-SHIP, FAIRe and external tiles: CLUSTER.md X9a/X9b, so the coverage comparison has one SST source on both
  sides (otherwise smooth OSTIA texture could itself mark reference tiles as unfamiliar).

## R110. All-OSTIA SST barely moves Granite embeddings and is undetectable (X9 control; 2026-12-02; coverage project)

X9 re-embedded every Bio-GO-SHIP, FAIRe and external tile with SST = OSTIA − 0.142 K on every pixel, as the ocean
reference tiles (R109). Cluster logs: offset kind `default` for all tiles (3,503 / 5,553 / 126 / 174 / 387), 0 tiles
with SST gaps. Rows match the sst_l4 embeddings tile by tile, so the same tiles are compared and only the SST channel
differs. Script `scripts/sst_ostia_shift.py`; results `data/results/coverage/{sst_ostia_shift.csv, summary_sst_ostia.txt}`.

The 1,215 model tiles: 959 carry SLSTR pixels in sst_l4 (sst_source paired 928, filled 31), 256 were already OSTIA-only.

**1. Shift** between a tile's sst_l4 and sst_ostia embedding, median, and as a ratio to the tile's own neighbour
distance (nn5_all = mean distance to its 5 nearest other Bio-GO-SHIP tiles; lco = R106 leave-cruise-out 5-NN distance):

| Tiles | n | shift 512-d | / nn5_all | / lco | shift 32 PCs | / nn5_all | shift bio | / nn5_all | / lco | state RMSE shift | 90th pct bio / lco |
|---|---|---|---|---|---|---|---|---|---|---|---|
| all | 1,215 | 0.635 | 0.112 | 0.082 | 0.538 | 0.109 | 0.008 | 0.198 | 0.147 | 0.003 | 0.697 |
| SLSTR-carrying | 959 | 0.990 | 0.175 | 0.130 | 0.867 | 0.169 | 0.012 | 0.301 | 0.224 | 0.004 | 0.816 |
| already OSTIA-only | 256 | 0.119 | 0.017 | 0.013 | 0.108 | 0.019 | 0.001 | 0.028 | 0.023 | 0.000 | 0.055 |

(Already-OSTIA tiles move a little because their offset changed from the cruise median to −0.142 K.) Share of
SLSTR-carrying tiles whose bio shift exceeds their leave-cruise-out bio distance: 0.067; in 512-d: 0.013. Mean change in
predicted state fraction (ostia − l4), SLSTR-carrying tiles: c1 +0.0013, c2 −0.0022, c3 +0.0004, c4 +0.0015, c5 +0.0003,
c6 +0.0000, c7 −0.0001, c8 −0.0002.

**2. Detectability** (classifier sst_l4 vs sst_ostia embedding of the same tiles, out-of-fold AUC, 5 folds by cruise):
all tiles logistic 0.523, boosting 0.527; SLSTR-carrying logistic 0.527, boosting 0.535; SLSTR-carrying in bio space
(8 predicted fractions), boosting 0.530.

**3. Leave-one-cruise-out skill:**

| Train / test | State pooled R² | Median state RMSE | KO pooled R² | Within-cruise state R² |
|---|---|---|---|---|
| sst_l4 / sst_l4 (as now) | 0.5657 | 0.0725 | 0.1999 | 0.5160 |
| sst_l4 / sst_ostia | 0.5687 | 0.0724 | 0.2008 | 0.5214 |
| sst_ostia / sst_ostia | 0.5729 | 0.0724 | 0.2013 | 0.5219 |

**4. External sets** (Bio-GO-SHIP model alone; median bio shift; state RMSE and d_bio with sst_l4 on both sides →
sst_ostia on both sides): EMO BON (63) shift 0.0168, RMSE 0.1966 → 0.1965, d_bio 0.1142 → 0.1240; JGI other (9) 0.0157,
0.2082 → 0.2078, 0.1104 → 0.1076; Monterey (38) 0.0173, 0.2835 → 0.2826, 0.1020 → 0.1003; Tara (79) 0.0100, 0.0705 →
0.0658, 0.0421 → 0.0432 (Bio-GO-SHIP SLSTR tiles: 0.0116).

Conclusions.
- **Swapping SLSTR for OSTIA is safe.** A tile moves about 13% of its leave-cruise-out neighbour distance in the raw
  embedding (22% in bio space); predicted states change by 0.004 RMSE; skill is unchanged or slightly higher (state
  R² 0.566 → 0.573, KO 0.200 → 0.201). This is unlike blanking SST (R11/R12: −0.15 to −0.2 R²): OSTIA carries the
  temperature Granite needs; the SLSTR fine texture adds nothing measurable.
- **The SST source is invisible to a classifier** (AUC 0.52–0.535), so a domain classifier Bio-GO-SHIP vs reference
  will not learn "smooth SST = reference". The R106–R108 findings hold with all-OSTIA embeddings (external errors and
  distances move by < 0.01, except EMO BON d_bio 0.114 → 0.124).
- For the coverage analysis, use the all-OSTIA embeddings on both sides anyway (same SST source as the reference tiles,
  no cost). For future tile pulls, SLSTR downloads can be skipped.

## R111. Ocean reference draw (X8): Bio-GO-SHIP covers the clear open ocean about as well as one cruise is covered by the other twelve (2026-12-03; coverage project)

**Data.** X8 (CLUSTER.md) drew 6,000 random ocean points, area-weighted: 500 anchors at random days from 2016-06 to
2025-06, each with 12 points that share the day. Tiles were cut with all-OSTIA SST (R109). The SST log confirms it:
- All 2,044 tiles have `sst_source` none, 0 SLSTR pixels, offset kind `default` (−0.142 K).
- 7 tiles have SST valid fraction < 0.5.
- 1,810 points have a best clear tile with an embedding.

**Points without a status row.** 1,316 points (58 whole anchors; 134 more anchors partly) have no row in
site_tile_status, meaning no daytime OLCI scene on the day.
- Share with a status row: 0.57 in 2016, 0.50 in 2017, 0.51 in 2018, then 0.85 to 0.98 from 2019 on.
- This fits single-satellite (Sentinel-3A) swath gaps before Sentinel-3B was fully operational.
- They count as not imageable.

**Variant.** Bio-GO-SHIP and the external sets use their all-OSTIA embeddings (`BGS_SST=ostia`,
`scripts/sst_variant.py`): the same tiles, rows checked by tile_id, so all three sides share one SST source.
- R106–R108 were rerun in this variant: `scripts/coverage_{error,offset,error_classifier}.py` →
  `data/results/coverage_ostia/`.
- Reference and domain results: `scripts/coverage_reference.py` and `scripts/coverage_domain.py` →
  `data/results/coverage_reference/ocean_reference_ostia/`.
- Map: `scripts/coverage_reference_map.py` → `figures/output/coverage_reference_map.png/pdf`.
- With the default (l4), `coverage_offset.py` reproduces `data/results/coverage/` byte for byte.

**1. R106–R108 with all-OSTIA embeddings** (sst_l4 value in brackets):
- Bio-GO-SHIP leave-cruise-out, d_bio vs state error:
  - pooled ρ 0.579 (0.567);
  - within-cruise median ρ 0.384 (0.178);
  - cruise means ρ 0.863 (0.824), 13 of 13 cruises positive.
- d_bio vs KO error: pooled ρ 0.415 (0.410), within-cruise median 0.320 (0.345).
- d_raw512 vs state error: pooled ρ 0.468 (0.460), within-cruise median 0.311 (0.258).
- External medians: state error (sum of squares) and d_bio:

  | Set | n | State error | d_bio |
  |---|---|---|---|
  | Tara | 79 | 0.0347 | 0.0432 |
  | JGI other | 9 | 0.3454 | 0.1076 |
  | EMO BON | 63 | 0.3090 | 0.1240 |
  | Monterey Bay | 38 | 0.6393 | 0.1003 |

- External pooled ρ of d_bio vs error: states 0.630, KO 0.702.
- Offset removed (R107). Median states RMSE, raw → offset removed:

  | Set | Raw | Offset removed |
  |---|---|---|
  | Bio-GO-SHIP | 0.0724 | 0.0608 |
  | Tara | 0.0658 | 0.0640 |
  | JGI other | 0.2078 | 0.0831 |
  | EMO BON | 0.1962 | 0.1325 |
  | Monterey Bay | 0.2826 | 0.0645 |

- Ratio to the Bio-GO-SHIP error expected at the same d_bio, offset removed: Tara 1.15, JGI other 1.04, EMO BON 1.56,
  Monterey Bay 0.77.
- EMO BON with an offset per station × fraction: median RMSE 0.0874 (60 of 63 rows).
- Error classifier, rmse_states, pooled external AUC:

  | Features | AUC |
  |---|---|
  | d_bio | 0.894 |
  | d_raw512 | 0.799 |
  | recon | 0.817 |
  | all three | 0.887 |

- With the offset removed: d_bio 0.681, all three 0.691.
- These are the same conclusions as R106–R108.

**2. Reference draw: cloud and daylight** (each point = equal ocean area):
- Imageable: 4,684 (0.781). Never imageable: 0.219.
- Clear: 1,810 (0.302). Clear share of imageable: 0.386.
- Imageable but no clear tile in its cell or band: 0.015.
- Imageable and cloudy (covered by the weighting): 0.464.
- P(clear | imageable) by band:
  - Southern Ocean: −70° band 0.062, −60° band 0.181, −50° band 0.271.
  - Subtropics and tropics: 0.38 to 0.52.
  - North: 50° band 0.181, 60° band 0.071, 70° band 0.091, 80° band 0.000.
- Clear-tile weights range 1.65 to 56.87; effective n is 1,036 of 1,810.

**3. Drift checks.**
- Reference raw OLCI band means and SDs fall outside the Bio-GO-SHIP 1st–99th percentile for 1.5–3.3% of tiles.
- SST_mean outside that range: 0.009.
- Clear reference tiles within 50 km of a coast vertex (Natural Earth 110 m): 41. Near ice: 1.
- Any predicted fraction outside [−0.05, 1.05]: 198 (0.109), against 84 of 1,215 Bio-GO-SHIP tiles in sample.
- Median predicted fractions: c1 0.106, c2 0.024, c3 0.066, c4 0.356, c5 0.223, c6 0.047, c7 0.069, c8 0.009.
- 99th percentiles of the coastal states: c6 0.084, c7 0.259, c8 0.090. The reference draw is open ocean.

**4. Reliability** (d_bio of a reference tile = mean distance to its 5 nearest of the 1,215 Bio-GO-SHIP tiles):
- Area-weighted quartiles 0.041 / 0.056 / 0.081, against Bio-GO-SHIP leave-cruise-out 0.039 / 0.054 / 0.079.
- Area beyond the Bio-GO-SHIP leave-cruise-out 90th percentile (0.106): 0.110 (0.10 expected if the ocean looked
  like a held-out cruise).
- Area-weighted median expected state RMSE 0.071; Bio-GO-SHIP leave-cruise-out observed median 0.072.
- Leave-cruise-out curve (d_bio decile median → median state RMSE):

  | Decile | d_bio | State RMSE |
  |---|---|---|
  | 1 | 0.029 | 0.054 |
  | 2 | 0.034 | 0.048 |
  | 3 | 0.039 | 0.051 |
  | 4 | 0.045 | 0.054 |
  | 5 | 0.051 | 0.066 |
  | 6 | 0.058 | 0.074 |
  | 7 | 0.067 | 0.088 |
  | 8 | 0.079 | 0.109 |
  | 9 | 0.095 | 0.112 |
  | 10 | 0.123 | 0.113 |

**5. Partition** (weighted k-means on the clear reference tiles). Clusters with no Bio-GO-SHIP tile, and with
under-sampling ratio > 2 (ratio = area share / Bio-GO-SHIP tile share):

| Space | k | No-BGS clusters (area) | Ratio > 2 (area) | ρ(ratio, BGS LCO RMSE) |
|---|---|---|---|---|
| raw32 | 20 | 0 (0.000) | 4 (0.254) | 0.232 |
| raw32 | 30 | 1 (0.006) | 8 (0.306) | 0.056 |
| raw32 | 50 | 1 (0.004) | 14 (0.316) | 0.041 |
| bio | 20 | 1 (0.008) | 7 (0.325) | −0.044 |
| bio | 30 | 1 (0.006) | 10 (0.348) | 0.003 |
| bio | 50 | 1 (0.006) | 17 (0.385) | −0.080 |

**Raw vs bio** (k = 30): area in an under-sampled cluster:

| Raw only | Bio only | Both | Neither |
|---|---|---|---|
| 0.064 | 0.106 | 0.242 | 0.588 |

ρ of (raw percentile − bio percentile) with: |lat| −0.424, OSTIA SST 0.375, valid fraction −0.022, band mean −0.085,
band SD 0.080, coast distance 0.064.

**Under-sampled bio clusters** (k = 30, ratio > 2), ranked by area share × median expected RMSE:

| Cluster | Area | n BGS | Ratio | Expected RMSE | Median lat, lon | Season | Dominant state |
|---|---|---|---|---|---|---|---|
| 0 | 0.0814 | 26 | 3.80 | 0.068 | −55.5, −19.2 | SON | c2 |
| 11 | 0.0721 | 37 | 2.37 | 0.063 | −4.4, −106.0 | JJA | c4 |
| 3 | 0.0378 | 10 | 4.59 | 0.111 | −0.1, −99.0 | DJF | c4 |
| 20 | 0.0311 | 7 | 5.39 | 0.103 | −49.9, 0.4 | SON | c2 |
| 13 | 0.0381 | 16 | 2.89 | 0.081 | 46.3, −69.2 | MAM | c2 |
| 26 | 0.0238 | 8 | 3.61 | 0.112 | −42.6, 111.1 | SON | c2 |
| 9 | 0.0235 | 4 | 7.15 | 0.113 | 35.9, −22.2 | DJF | c3 |
| 22 | 0.0197 | 7 | 3.43 | 0.112 | −2.8, −90.9 | JJA | c4 |
| 19 | 0.0148 | 2 | 9.00 | 0.112 | 42.3, −127.9 | MAM | c2 |
| 14 | 0.0058 | 0 | inf | 0.113 | −3.4, 48.9 | SON | c1 |

In plain terms:
- Subantarctic Atlantic and Indian sectors (clusters 0, 20, 26).
- Eastern tropical Pacific and the equatorial cold tongue (clusters 11, 3, 22).
- NW Atlantic slope / Gulf of Maine (13).
- Subtropical NE Atlantic in winter (9).
- NE Pacific off Oregon (19).
- A small western Indian Ocean cluster (14).

**6. Domain classifier** (Bio-GO-SHIP 1,215 vs 1,810 clear reference tiles; class totals equal; out of fold by cruise or
anchor):

| Space | Model | Domain AUC | Area with coverage < 0.1 | Area with coverage < 0.01 | BGS within-cruise ρ with RMSE | BGS pooled ρ |
|---|---|---|---|---|---|---|
| raw32 | logistic | 0.567 | 0.026 | 0.000 | 0.120 | 0.228 |
| raw32 | quadratic | 0.593 | 0.060 | 0.010 | 0.110 | 0.191 |
| raw32 | boosting | 0.580 | 0.050 | 0.000 | 0.023 | 0.208 |
| bio | logistic | 0.576 | 0.006 | 0.000 | −0.041 | 0.184 |
| bio | quadratic | 0.557 | 0.022 | 0.002 | 0.084 | 0.249 |
| bio | boosting | 0.588 | 0.078 | 0.000 | 0.083 | 0.297 |

External rows pooled, AUC for high error, domain novelty (best of the 6) vs d_bio:

| Error | Novelty AUC | d_bio AUC |
|---|---|---|
| rmse_states | 0.736 | 0.899 |
| rmse_states_off | 0.501 | 0.715 |
| err_ko | 0.736 | 0.870 |
| err_ko_off | 0.705 | 0.859 |

Median novelty (−logit P), bio/logistic: EMO BON 0.30, JGI other 0.98, Monterey Bay 0.45, Tara −0.07,
reference −0.05, Bio-GO-SHIP (out of fold) −0.11.

**Conclusions.**
- **In the clear open ocean, Bio-GO-SHIP is not thin overall.**
  - A random clear ocean tile sits as far from the 1,215 Bio-GO-SHIP tiles as a held-out cruise tile sits from the
    other 12 cruises: same d_bio quartiles, 11% of area beyond the 90th percentile, and expected RMSE 0.071 vs 0.072.
  - A classifier barely tells them apart (AUC 0.56–0.59).
- **Thin spots are regional, not a missing ocean type.**
  - About a third of the area (0.35 at bio k = 30) is in clusters sampled at less than half their area share.
  - Their Bio-GO-SHIP tiles are not worse predicted (ρ(ratio, RMSE) ≈ 0), so under-sampling alone does not mean high
    error.
  - Ranked by area × expected error, the priorities are:
    - the subantarctic Atlantic and Indian sectors;
    - the eastern tropical and equatorial Pacific;
    - the NW Atlantic slope;
    - the NE Pacific;
    - the winter subtropical NE Atlantic.
- **Use d_bio, not a domain classifier, as the coverage score.** The domain novelty ranks external errors worse than
  d_bio (AUC 0.50–0.74 vs 0.72–0.90). It finds little to separate, so its probability is mostly noise.
- **What the draw cannot see.**
  - Coasts and shelves: 41 of 1,810 clear tiles lie within 50 km of the coast, and predicted c6–c8 stay below 0.1.
    Yet the large external errors (EMO BON, Monterey Bay, JGI) are coastal (R107).
  - Area never imaged (0.219: polar night, sea ice, 2016–18 swath gaps).
  - Persistently cloudy high latitudes, which rest on few clear tiles (P(clear | imageable) < 0.2 poleward of 50°).
  - A coastal reference draw is the needed next step for the sampling question where it matters most.
- **Real units on the x-axis (2026-12-03, user request).** The ticks now give each fifth's median phosphate:
  0.07, 0.08, 0.12, 0.14, 0.18 µmol/kg. Phosphate IQR by fifth: 0.037–0.100, 0.000–0.120, 0.029–0.138, 0.090–0.166,
  0.159–0.472. The fifths are formed within cruises, so in absolute units they overlap.
- **A true absolute axis was tested and not used.** Bins of absolute phosphate (edges 0.025, 0.05, 0.08, 0.12, 0.16,
  0.25, 0.5; 32–92 tiles and 5–7 cruises per bin) are dominated by a few cruises each.
  - With cruise centring, Pho regulon by bin: +0.12, +0.09, +0.25, −0.03, −0.08, −0.19, −0.15, +0.01. Urease is flat
    until the top bin (−1.30).
  - Without centring: Pho regulon +0.48, +0.44, +0.21, −0.34, −0.60, −0.51, +0.07, −0.19. phnCDE also falls (+0.28 →
    −0.55), which marks cruise confounding: P18 and HLY2202-2022 hold most high-phosphate tiles.
- **Simpler histogram versions (2026-12-03, user question).** `scripts/pho_error.py` computes the within-cruise rank
  correlation with in-situ phosphate (same test, 445 tiles, 10 cruises) of (a) the gene itself and (b) Granite's
  held-out prediction error (observed − predicted; 32 PCs, ridge, cruise held out). It writes
  `data/results/pho_case/error_rho.csv`. Preview figure: `figures/output/pho_hist_versions.png`
  (`scripts/pho_error_preview.py`; not a paper figure). Percentile among the 3,179 core prokaryotic KOs in brackets.

  | Version | Null median / 5th / 95th pct | Pho regulon (phoR, phoB, phoU, ompR) | pst (S, C, A, B) | ureAB | phnC, D, E |
  |---|---|---|---|---|---|
  | gene itself | −0.124 / −0.337 / +0.187 | −0.400 (0.9), −0.559 (0.0), −0.535 (0.1), −0.470 (0.1) | −0.455 (0.2), −0.438 (0.3), −0.442 (0.2), −0.431 (0.4) | −0.401 (0.9) | −0.274 (14.7), −0.269 (16.0), −0.318 (7.1) |
  | Granite error | −0.061 / −0.213 / +0.118 | −0.329 (0.1), −0.387 (0.0), −0.276 (0.6), −0.272 (0.8) | −0.276 (0.6), −0.232 (2.7), −0.185 (9.3), −0.211 (5.3) | −0.242 (2.0) | −0.016 (66.0), −0.023 (63.9), −0.052 (53.6) |
  | species residual (current) | +0.024 / −0.159 / +0.193 | −0.252 (0.8), −0.325 (0.1), −0.342 (0.1), −0.251 (0.9) | −0.216 (1.8), −0.261 (0.6), −0.293 (0.2), −0.275 (0.4) | −0.246 (0.9) | +0.023 (49.8), −0.092 (13.3), −0.093 (13.2) |

  **Reading.**
  - The gene itself does not separate the groups. Most genes fall with phosphate (null median −0.12, because
    communities change with phosphate), and phnCDE also sit in the tail (7–16th percentile).
  - Granite's error separates them as well as the residual does: Pho regulon 0.0–0.8th percentile, phnCDE at the
    null (54–66th). pst is weaker (0.6–9.3th).
  - But it answers a different question. "Where the satellite model is wrong, phosphate explains it" motivates the
    PISCES phosphate gain of Figure 3b. It does not show the response is beyond community composition, because Granite
    can also miss a community change.

## R112. Method note: seasonal, cloud-free reference draw with a coastal stratum (CLUSTER.md X10; 2026-12-03; coverage project)

**Why.** R111 showed the limits of X8:
- one random day per anchor;
- 61% of imageable points cloudy;
- each anchor seen in one season;
- 41 of 1,810 clear tiles within 50 km of the coast.

**The user's decisions.**
- More tiles first.
- All seasons cloud-free rather than all years.
- Coasts before open ocean.
- Domain classifier dropped.
- The model to be discussed next: PCA / clusters on the Granite embeddings themselves.

**Points** (`scripts/build_seasonal_reference.py`, seed 1; `data/external/seasonal_reference/points.csv`): 7,800 points
in 650 anchors, 12 points each (an anchor and 11 companions).

| Stratum | Anchors | Points | Placement | Distance to coast, km (quartiles) |
|---|---|---|---|---|
| Coastal | 400 | 4,800 | Uniform by area 5–100 km from the Natural Earth 10 m coast, abs(lat) ≤ 70°, companions within 250 km in the same band | 25.3 / 47.9 / 73.4 |
| Open | 250 | 3,000 | A random subset of the 500 X8 anchors, same points | 217.6 / 487.3 / 915.9 |

Points by abs(lat) band:

| abs(lat) band | Coastal | Open |
|---|---|---|
| 0–15° | 1,738 | 1,006 |
| 15–30° | 1,246 | 708 |
| 30–45° | 769 | 573 |
| 45–60° | 557 | 377 |
| 60–75° | 490 | 295 |
| ≥ 75° | 0 | 41 |

The coastal stratum leans tropical because archipelagos (Indonesia, the Philippines) hold much area within 100 km of a
coast. Oceanic islands count as coastal by distance.

**Choosing days.**
- The tiled OL_2_WFR scenes carry no cloud attribute in the catalogue. The level-1 frame of the same overpass
  (OL_1_EFR) carries `brightCover` (% bright pixels: cloud, ice, glint; frame ~1,200 km).
- Per anchor: all EFR frames from 2019 to 2024 with brightCover ≤ 35. If a season has fewer than 10, the anchor is
  re-queried with ≤ 70.
- Per (anchor, season): the clearest frame first. Retries go on the next clearest, ≥ 10 days from earlier tries, while
  fewer than 6 of 12 points have a clear tile, up to 3 tries.
- Only that overpass is searched: OL_2_WFR frames from 4 min before to 4 min after the EFR frame, in the bounding box of
  the anchor's points.
- SST is all-OSTIA as in X8.

**Live test on 4 anchors** (2 coastal, 2 open), from the Mac:
- 15 of 16 anchor-seasons had candidates. One open-ocean anchor has none in one season, probably polar night or ice.
- At ≤ 60: median 469 candidate frames per anchor-season (quartiles 450 / 469 / 487). At ≤ 35: quartiles 200.5 /
  282.5 / 334.75.
- brightCover of the clearest frame per anchor-season, quartiles: 3.5 / 6.0 / 9.5.
- 1.27–1.33 WFR scenes per try (X8: 2.3 per anchor-day with a ±0.5-day window).
- Catalogue time:
  - ranking about 50 s per anchor serial, 12 s with 3 workers (about 2 h for 650 anchors);
  - scene search about 5 s per try.
- Round 1 plans up to 2,600 tries (650 anchors × 4 seasons), about 3,400 scenes against X8's 1,152.

**Runtime estimate (added 2026-12-03).** X8 throughput on Morrill (`product_log.csv`, status done): 1,152 scenes,
33.16 s per scene, 10.61 h. Round 1 of X10 (about 3,400 scenes) ≈ 31 h at that rate, more if the clearer days mean more
band downloads per scene; with retry rounds the job will probably need one resubmit after 48 h (it resumes).

## R113. Granite's own space: clustered, the external sets sit in few clusters, and clusters carry error, but the under-sampling ratio does not (2026-12-03; coverage project)

Quick check before X10 returns, on data already in hand. Script `scripts/granite_cluster_check.py` (run with
`BGS_SST=ostia`), figure `scripts/granite_cluster_figure.py` → `figures/output/granite_clusters.png/pdf`, outputs in
`data/results/coverage_reference/granite_clusters_ostia/` (`summary.txt`, `tiles.csv`, `clusters_k12.csv`,
`clusters_k30.csv`, `k_scan.csv`).

**Space.** No state model: StandardScaler + PCA fitted on the 1,810 clear X8 reference tiles (all-OSTIA), 32 PCs.
Variance explained by PC1–5: 0.342, 0.202, 0.132, 0.085, 0.036; by 32 PCs 0.976. Projected: Bio-GO-SHIP 1,215 tiles;
external 189 (Tara Pacific 79, EMO BON 63, Monterey Bay 38, JGI other sites 9). Error labels as `coverage_error.py`:
Bio-GO-SHIP leave-cruise-out state error, external zero-shot error of the Bio-GO-SHIP model (sum of squares over the 8
states).

**1. Is it clustered?** Yes, coarsely. k-means on the reference tiles vs a Gaussian null with the same covariance (5 draws):

| k | silhouette | null silhouette (sd) | gap (sd) |
|---|---|---|---|
| 2 | 0.268 | 0.189 (0.006) | 0.051 (0.004) |
| 3 | 0.335 | 0.149 (0.003) | 0.248 (0.007) |
| 4 | 0.347 | 0.133 (0.002) | 0.347 (0.005) |
| 5 | 0.346 | 0.126 (0.004) | 0.421 (0.005) |
| 6 | 0.288 | 0.117 (0.001) | 0.464 (0.004) |
| 8 | 0.291 | 0.109 (0.001) | 0.545 (0.006) |
| 10 | 0.268 | 0.102 (0.003) | 0.629 (0.005) |
| 12 | 0.270 | 0.100 (0.003) | 0.666 (0.006) |
| 15 | 0.244 | 0.094 (0.003) | 0.721 (0.008) |
| 20 | 0.228 | 0.086 (0.002) | 0.791 (0.004) |
| 30 | 0.204 | 0.077 (0.003) | 0.878 (0.003) |
| 40 | 0.193 | 0.074 (0.002) | 0.953 (0.004) |

(Full scan k = 2–20, 25, 30, 35, 40 in `k_scan.csv`.) Silhouette peaks at k = 4–5 (0.347 / 0.346) and is 2.6× the null
there; the gap rises with k without an elbow. Hopkins (PC1–5; 0.5 = uniform): reference 0.891, Gaussian null 0.713.
Reading: a few broad regimes, continuous structure within them; no sharp clusters at k = 30.

**2. Do the sampled sets group?** Every tile to the nearest reference centroid (weighted k-means, cloud-corrected area).
Effective number of clusters (exp entropy) vs random area draws of the same size, mean (5th–95th pct):

| set | n | k = 12: hit, effective, random | k = 30: hit, effective, random |
|---|---|---|---|
| Bio-GO-SHIP | 1,215 | 12, 10.05, 10.23 (10.00–10.44) | 29, 22.95, 24.63 (23.95–25.32) |
| EMO BON | 63 | 7, 4.51, 9.36 (8.10–10.39) | 9, 7.18, 19.40 (16.85–22.25) |
| JGI other sites | 9 | 3, 2.34, 5.63 (3.71–7.72) | 5, 4.33, 7.19 (5.35–9.00) |
| Monterey Bay | 38 | 3, 2.28, 8.83 (7.25–10.03) | 2, 1.23, 16.42 (13.59–19.08) |
| Tara Pacific | 79 | 9, 6.22, 9.55 (8.61–10.43) | 20, 13.62, 20.32 (17.47–22.98) |

Bio-GO-SHIP spreads over the clusters almost like a random draw of ocean area; the coastal sets (EMO BON, Monterey Bay,
JGI) sit in a few clusters, at the low-PC1 end of the space (figure panel a), where the reference has few tiles.
Ocean area in clusters with no Bio-GO-SHIP tile: 0.000 (k = 12), 0.006 (k = 30); with under-sampling ratio > 2:
0.256 (k = 12), 0.295 (k = 30).

**3. Do clusters mark error?** Share of log10 state error variance between clusters (eta²), permutation p (1,000):

| set | k = 12: eta² (perm. mean), p | k = 30: eta² (perm. mean), p | Spearman error vs d_granite |
|---|---|---|---|
| Bio-GO-SHIP (n 1,215) | 0.440 (0.009), 0.000 | 0.484 (0.023), 0.000 | 0.469 |
| EMO BON (63) | 0.090 (0.097), 0.486 | 0.132 (0.128), 0.410 | 0.025 |
| Monterey Bay (38) | 0.049 (0.054), 0.412 | 0.038 (0.029), 0.279 | 0.508 |
| Tara Pacific (79) | 0.589 (0.103), 0.000 | 0.652 (0.245), 0.000 | 0.038 |
| external, all (189) | 0.688 (0.052), 0.000 | 0.814 (0.139), 0.000 | 0.522 |

d_granite = mean distance to the 5 nearest Bio-GO-SHIP tiles in this space (leave-cruise-out for Bio-GO-SHIP).
Partly cruise / set effects, but not only. With cruise means (Bio-GO-SHIP) or set means (external) removed, permuting
within cruise / set:
- k = 12: Bio-GO-SHIP 0.138 (perm. 0.008); external 0.337 (0.061); both p 0.000.
- k = 30: Bio-GO-SHIP 0.153 (0.021); external 0.416 (0.171); both p 0.000.

**But under-sampling ratio does not track error.** Per cluster with ≥ 5 Bio-GO-SHIP tiles, Spearman of the ratio with
the median Bio-GO-SHIP LCO error: k = 12, 0.301 (p 0.342, 12 clusters); k = 30, −0.041 (p 0.836, 28 clusters).
External tiles, ratio of their cluster vs error: 0.128 (k = 12, n 189), −0.129 (k = 30, n 184). At k = 30, 5 external
tiles fall in the cluster with no Bio-GO-SHIP tile (median error 0.2246 vs 0.1883 for the rest).

**Conclusion.** Granite space has structure (a few broad regimes), and which cluster a tile is in says a lot about how
well the Bio-GO-SHIP model predicts it, beyond cruise and dataset. How under-sampled a cluster is (area vs sample share)
says nothing about its error. So, per the user's decision (COVERAGE_PROJECT.md, 2026-12-03), sampling need should be
expected error per cluster (or per tile), not the ratio. Limits: error labels exist only where there are samples (the
1,215 Bio-GO-SHIP tiles and 189 external tiles), so the error of an unsampled cluster must be predicted from its
features. The reference here is open-ocean X8 only (41 coastal tiles), so the coastal end of the space is thin; redo
with X10.

## R114. X10 round 1 on Morrill (job 92765; 2026-12-04; coverage project)

Round 1 (one try per anchor-season, clearest overpass by brightCover), from the job's .out:
- Tries searched: 2,536; tries with no WFR scene: 19; 2,368 OLCI scenes (0.94 per try; 1.10 TB as full archives).
- Sites: 30,432; with at least one clear tile: 20,586 (0.676). Site status: 20,586 ok, 2,968 cloudy or outside,
  2,747 all cloudy, 3,831 outside every scene.
- State per anchor-season after round 1:

| stratum | satisfied (≥ 6 of 12 clear) | exhausted | no candidate | pending |
|---|---|---|---|---|
| coastal | 1,218 | 343 | 35 | 4 |
| open | 702 | 267 | 29 | 2 |

- Median clear points per anchor-season (of 12): coastal DJF 9, MAM 9, JJA 10, SON 10; open DJF 8, MAM 8, JJA 7, SON 7.
- X8's random days left 0.386 of imageable points clear; the clearest-overpass choice gives 0.676 of sites.

**Bug: no retries were planned.** The 610 "exhausted" anchor-seasons had one try each. `plan_seasonal_round.py`
converted times to days with `astype("int64") / 86400e9`, which assumes nanosecond timestamps. pandas 3 parses these
strings at microsecond resolution, so every gap was 1,000× too small and no candidate passed the ≥ 10-day test. Fixed
(resolution-independent conversion; tested on a mock round). Two scenes lack `geo_coordinates.nc` in the archive
(S3A 20240419T115543, S3B 20240419T230939); they no longer hold their tries pending (the 6 pending anchor-seasons).
Rounds 2–3 (up to 610 retries, about 575 scenes, about 5 h each at 33 s/scene) follow on resubmission.

**Addendum (2026-12-05).** Job 92765 did not finish: in round 2 its only scenes were the 2 broken ones, both failed, and
`download_tiles.py` exits non-zero when every scene of a run fails (`set -e` stopped the job before SST fill and
pooling; the embed job then skipped the set for lack of an SST manifest). `download_tiles.py` now skips scenes logged
in product_log.csv as missing a file. The resubmitted tiles job planned 608 round-2 retries (plan.csv: 2,536 round-1
and 608 round-2 tries).

## R115. X10 round-1 embeddings: coasts sit far from Bio-GO-SHIP in Granite space, seasons move tiles between clusters, and with coastal tiles in the reference, cluster under-sampling begins to track external error (2026-12-05; coverage project)

**Data check.** Round-1 embeddings (seasonal_sst_fill + external_embed, SETS=seasonal_reference), placed in
`data/external/seasonal_reference/` (copied from `coverage_project/`; points.csv identical to git):
- 20,601 tiles × 512, all finite; 20,586 sampled points with a best tile; all-OSTIA SST except 12 tiles with no SST
  (anchors SR_O0037 and SR_O0183, DJF; dropped).
- 19 pairs of identical embeddings: two nearby coastal points shifted to the same clear window (same scene, same tile
  centre); counted once.
- Analysed: 20,574 tiles (coastal 13,306, open 7,268), 7,338 points.

**Method.** `scripts/granite_cluster_check.py --ref x10` (BGS_SST=ostia): as R113, but the Granite space (StandardScaler
+ PCA, 32 PCs) and the k-means partitions are fitted on the X10 tiles. Area weights: the coastal band (5–100 km,
|lat| ≤ 70) has area share f = 0.103 (share of the 3,000 open-stratum points inside it). Within band and offshore
groups, seasons weigh equally. Tiles per group and season: band DJF 3,384, MAM 3,394, JJA 3,667, SON 3,716; offshore
1,678 / 1,637 / 1,529 / 1,569. Variance explained by PC1–5: 0.292, 0.231, 0.161, 0.072, 0.050; 32 PCs 0.976.
Outputs `data/results/coverage_reference/granite_clusters_x10_ostia/`; figure `scripts/x10_coverage_figure_r115.py` →
`figures/output/x10_coverage_r115.png/pdf` (renamed 2026-12-05; superseded by the R116 figure).

**1. Clustered, slightly more than X8.** Silhouette (sample of 5,000) vs Gaussian null: k = 2 0.265 / 0.166; 3 0.303 / 0.147;
4 0.350 / 0.127; 5 0.363 / 0.125; **6 0.371 / 0.119**; 7 0.343 / 0.116; 8 0.301 / 0.110; 10 0.286 / 0.100; 12 0.283 / 0.096;
15 0.256 / 0.091; 20 0.226 / 0.083; 30 0.205 / 0.075; 40 0.193 / 0.070 (all in `k_scan.csv`). Gap rises steadily
(0.060 at k = 2 to 0.997 at k = 40). Hopkins (PC1–5): 0.928, null 0.819.

**2. Grouping.** Effective number of clusters vs random area draws, mean (5th–95th):

| set | k = 12 | k = 30 |
|---|---|---|
| Bio-GO-SHIP (1,215) | hit 12, eff. 9.50 vs 10.35 (10.11–10.59) | hit 29, eff. 22.61 vs 26.19 (25.57–26.78) |
| EMO BON (63) | 7, 5.19 vs 9.57 (8.45–10.61) | 12, 8.62 vs 20.49 (17.73–23.40) |
| JGI other sites (9) | 3, 2.62 vs 5.57 (3.71–7.72) | 3, 2.55 vs 7.34 (5.35–9.00) |
| Monterey Bay (38) | 3, 1.39 vs 8.92 (7.53–10.26) | 3, 1.51 vs 17.42 (14.54–20.34) |
| Tara Pacific (79) | 9, 4.98 vs 9.70 (8.65–10.67) | 17, 11.92 vs 21.61 (19.17–24.32) |

Ocean area in clusters with ratio > 2: 0.202 (k = 12), 0.204 (k = 30); by stratum, coastal 0.144 / open 0.208 (k = 12),
coastal 0.279 / open 0.196 (k = 30). Area in clusters with no Bio-GO-SHIP tile: 0.000 (k = 12), 0.008 (k = 30; one
cluster, 4 EMO BON and 2 Tara Pacific tiles, median d_granite 25.8). Per-cluster tables with stratum and season mix:
`clusters_k12.csv`, `clusters_k30.csv`.

**3. Seasons move tiles between clusters.** Share of pairs in the same cluster:

| | k = 12 | k = 30 |
|---|---|---|
| same point, two seasons (22,208 pairs) | 0.382 | 0.239 |
| same anchor and overpass, two points ≤ 250 km apart (90,895 pairs) | 0.591 | 0.464 |
| coastal: two seasons / two points | 0.369 / 0.592 | 0.239 / 0.476 |
| open: two seasons / two points | 0.407 / 0.591 | 0.238 / 0.438 |

A point in another season changes cluster more often than a point 250 km away on the same day. Part of this may be
overpass-specific (glint, viewing angle, residual haze), not ocean change; untested.

**4. Errors.** eta² of log10 state error between clusters (permutation mean, p):
- k = 12: Bio-GO-SHIP 0.417 (0.009, 0.000); EMO BON 0.141 (0.099, 0.189); Monterey Bay 0.110 (0.055, 0.118); Tara Pacific
  0.233 (0.101, 0.010); external all 0.655 (0.052, 0.000).
- k = 30: Bio-GO-SHIP 0.482 (0.023, 0.000); EMO BON 0.218 (0.176, 0.241); Monterey Bay 0.055 (0.055, 0.374); Tara Pacific
  0.619 (0.204, 0.000); external all 0.777 (0.120, 0.000).
- Spearman error vs d_granite: Bio-GO-SHIP 0.461, EMO BON 0.034, Monterey Bay 0.503, Tara Pacific 0.026, external all 0.536.
- Under-sampling ratio vs median Bio-GO-SHIP LCO error per cluster: 0.196 (p 0.542, 12 clusters), 0.177 (p 0.359, 29).
- **Under-sampling ratio of an external tile's cluster vs its error: 0.661 (k = 12, n 189), 0.622 (k = 30, n 183)**; with
  the X8 reference (R113) 0.128 and −0.129. Caveat: the 189 tiles sit in few clusters (Monterey Bay in 3), so the
  effective n is small.

**5. Distance to Bio-GO-SHIP (d_granite) by coast, stratum and season.** Bio-GO-SHIP leave-cruise-out d_granite
quartiles 5.18 / 6.94 / 9.34, 90th pct 11.57.
- Stratum quartiles: coastal 5.72 / 7.59 / 9.67 (0.143 beyond the Bio-GO-SHIP 90th pct); open 4.94 / 6.58 / 8.51 (0.057).
- By distance to the coast (tiles, median, share beyond the 90th pct): 0–10 km 937, 9.854, 0.371; 10–25 km 2,543, 8.457,
  0.237; 25–50 km 3,878, 7.620, 0.134; 50–100 km 6,868, 7.046, 0.082; 100–300 km 1,628, 6.504, 0.052; 300–1,000 km 3,206,
  6.271, 0.045; > 1,000 km 1,514, 6.505, 0.035.
- Median by stratum and season: coastal DJF 7.42, MAM 7.51, JJA 7.74, SON 7.63; open 6.37, 6.49, 6.98, 6.53.
- Median by latitude band and season (DJF / MAM / JJA / SON): 0–23.5° N 7.30 / 6.82 / 6.49 / 6.58; 0–23.5° S 6.23 / 6.20 /
  7.59 / 7.39; 23.5–40° N 8.16 / 8.83 / 7.80 / 8.02; 23.5–40° S 7.84 / 8.12 / 7.84 / 8.09; 40–70° N 6.70 / 7.56 / 8.36 / 7.98;
  40–70° S 5.10 / 6.52 / 6.56 / 4.67; > 70° N 6.40 / 6.29 / 5.65 / 7.15; > 70° S 4.87 / 4.86 / – / –.
- External sets, median d_granite: EMO BON 12.18, JGI other sites 9.75, Monterey Bay 9.12, Tara Pacific 5.42.

**Reading.** (1) Coasts: distance from Bio-GO-SHIP rises steadily toward the shore; within 10 km, 37% of tiles are
farther than 90% of held-out Bio-GO-SHIP tiles are from the rest (open ocean 3.5–5%). Caveat: near-shore optics
(bottom reflectance, turbidity, adjacency to land) could inflate distance without a matching biological difference;
only coastal samples can tell. (2) Seasons matter: a point changes cluster between seasons more often than across 250 km.
Northern mid-latitudes in summer (JJA 8.36 vs DJF 6.70) and southern tropics in JJA/SON are farthest from Bio-GO-SHIP;
southern 40–70° in DJF/SON (when the Bio-GO-SHIP Southern Ocean lines were sampled) are closest. (3) With coastal
tiles in the reference, cluster under-sampling starts to track external error (0.62–0.66), though Bio-GO-SHIP's own
held-out error still does not. Expected error per cluster remains the target (R113).

## R116. Continuous Granite distance, calibrated to expected error; clusters dropped (2026-12-05; coverage project)

**Decision (user, after R115).** Clusters dropped: a silhouette of 0.37 means broad regimes, not distinct states, and
cluster under-sampling does not track Bio-GO-SHIP's own held-out error. Coverage is measured throughout by one continuous
quantity, the Granite distance to Bio-GO-SHIP, calibrated to expected error.

**Method.** `scripts/coverage_distance.py` (BGS_SST=ostia). Granite space as R115 (StandardScaler + PCA on the 20,574 X10
round-1 tiles, 32 PCs). d = mean distance to the 5 nearest Bio-GO-SHIP tiles; Bio-GO-SHIP itself leave-cruise-out.
p90 = 90th percentile of Bio-GO-SHIP's leave-cruise-out d = 11.565 (quartiles 5.182 / 6.937 / 9.335). Expected error =
isotonic fit of log10 state error (sum of squares over the 8 states) on d, Bio-GO-SHIP leave-cruise-out tiles, held flat
beyond. Outputs `data/results/coverage_reference/distance_x10_ostia/{tiles.csv, calibration.csv, summary.txt}`; figure
`scripts/x10_coverage_figure.py` → `figures/output/x10_coverage.png/pdf`.

**Calibration.** Expected error at the Bio-GO-SHIP median d 0.0296, at p90 0.0931; the curve is flat from just below p90
to the Bio-GO-SHIP maximum d (42.34), 0.0931. Observed Bio-GO-SHIP median error 0.0420. Bio-GO-SHIP: Spearman d vs error
0.461; median error beyond p90 0.0683, within 0.0390.

**Check on the external sets (zero-shot):**

| set | n | median d | beyond p90 | median error, observed | expected | observed / expected | Spearman(d, error) |
|---|---|---|---|---|---|---|---|
| EMO BON | 63 | 12.18 | 0.635 | 0.3090 | 0.0931 | 3.32 | 0.034 |
| JGI other sites | 9 | 9.75 | 0.111 | 0.3454 | 0.0931 | 3.71 | 0.600 |
| Monterey Bay | 38 | 9.12 | 0.000 | 0.6393 | 0.0814 | 7.86 | 0.503 |
| Tara Pacific | 79 | 5.42 | 0.063 | 0.0347 | 0.0244 | 1.42 | 0.026 |
| all external | 189 | 9.12 | 0.243 | 0.2002 | 0.0814 | 2.46 | 0.536 |

All external: Spearman expected vs observed 0.610; median error beyond p90 0.3117 (n 46) vs within 0.0963 (n 143).
Reading: d ranks reliability across sets, but the Bio-GO-SHIP calibration understates the level of external error
2.5-fold (Monterey Bay 7.9-fold, at a distance inside the Bio-GO-SHIP range): the dataset offset of R107 (states missing
from training). Expected error from d is a lower bound off the Bio-GO-SHIP domain; the curve also cannot rise past
Bio-GO-SHIP's own range.

**X10 tiles.** Beyond p90: 0.112 of tiles, area-weighted 0.057; area-weighted median expected error 0.0296.
- Coastal: beyond p90 0.143, median d 7.591, median expected error 0.0382. Open: 0.057, 6.582, 0.0296.
- By distance to the coast (tiles, beyond p90, median expected error): 0–10 km 937, 0.3714, 0.0931; 10–25 km 2,543,
  0.2367, 0.0676; 25–50 km 3,878, 0.1338, 0.0382; 50–100 km 6,868, 0.0818, 0.0376; 100–300 km 1,628, 0.0516, 0.0296;
  300–1,000 km 3,206, 0.0449, 0.0296; > 1,000 km 1,514, 0.0350, 0.0296.
- Beyond p90 by stratum and season (DJF / MAM / JJA / SON): coastal 0.140 / 0.137 / 0.159 / 0.135; open 0.073 / 0.048 /
  0.055 / 0.049.
- By latitude band and season (DJF / MAM / JJA / SON): 0–23.5° N 0.129 / 0.110 / 0.085 / 0.076; 0–23.5° S 0.117 / 0.095 /
  0.163 / 0.136; 23.5–40° N 0.151 / 0.160 / 0.135 / 0.147; 23.5–40° S 0.095 / 0.125 / 0.111 / 0.086; 40–70° N 0.125 / 0.081
  / 0.132 / 0.132; 40–70° S 0.026 / 0.043 / 0.096 / 0.030; 70–90° N 0.000 / 0.000 / 0.000 / 0.125; 70–90° S 0.000 / 0.000 /
  – / –.
- Map (figure panel a): 773 cells of 5° with ≥ 5 tiles; 54 have a share ≥ 0.4 (listed by cell, lower-left corner, in
  the R116 commit's check). They are almost all coastal or shelf seas: Gulf of Mexico and Caribbean, Hudson Bay, Guianas
  and the Amazon outflow, southern Brazil and Patagonian shelves, NW Africa off Senegal (143 tiles, 0.573), English
  Channel / southern North Sea, central Mediterranean, White Sea, East Africa and Mozambique Channel, Gulf of Aden,
  Bay of Bengal, Java Sea and Sumatra, South China Sea and Gulf of Tonkin, East China and Yellow Seas, NW and northern
  Australia incl. the Gulf of Carpentaria (135° E, 20° S: 70 tiles, 0.943), Great Australian Bight, Gulf of Alaska and
  Kamchatka. The open-ocean exception is the eastern equatorial Pacific (95° W, 5° S: 24 tiles, 0.708; 130° W, 5° S:
  14 tiles, 0.500).

## R117. X10 rounds 2–3 back: retries worked, but 2,883 new tiles were embedded with an empty SST channel (stale OSTIA cache); repair job; GOMECC4 note (2026-12-07; coverage project)

**Data back** (`coverage_project/`, copied to `data/external/seasonal_reference/`; the round-1 embeddings are kept in
`data/external/seasonal_reference/round1_backup/`). The round-tracking files (tile_log, plan, anchor_season_status,
product_log, sst_l4_log) in `coverage_project/` are still the 2026-12-05 copies; counts below come from the embeddings.
- 25,249 tiles × 512, all finite (summary.json: embedding 141.8 s on GPU). 25,229 sampled point-season-tries with a
  best tile. All 20,601 round-1 tiles come back with byte-identical embeddings (max abs difference 0.0).
- Clear tiles by try: 1 20,586; 2 3,705; 3 938. 1,188 point-seasons have clear tiles from more than one try.
- Point-seasons with a clear tile: 23,931 of 31,200 (0.767; round 1 alone 20,586, 0.660).
- Anchor-seasons with ≥ 6 of 12 points clear: coastal 1,490 of 1,600, open 919 of 1,000 (round 1: 1,218 and 702).
  With no clear point: coastal 62, open 40.
- Median clear points per anchor-season (DJF / MAM / JJA / SON): coastal 10 / 11 / 11 / 11, open 9 / 9.5 / 9 / 9.

**SST bug.** 5,652 tiles have `sst_source` none in the new manifest (round 1: 12). By try: 1 2,769 of 20,601; 2 2,395
of 3,708; 3 488 of 940. Cause: `fill_sst_l4.py` names OSTIA files `ostia_<anchor>_<run>.nc`, where run = the k-th group
of the anchor's tiles split at gaps > 5 days. The retries added dates, so run numbers moved to other date ranges, and the
files of the round-1 fill under those names were reused ("on disk"). Tiles whose date fell outside the reused file got
an all-NaN SST channel, with no error. Effect:
- try-2/3 tiles (2,883): written with no SST, embedded with SST = 0 fill: **these embeddings are wrong**;
- round-1 tiles (2,769): only their manifest row is wrong; the files kept the round-1 SST (not rewritten without
  `--overwrite`) and their embeddings are unchanged.
Fixes: OSTIA file names now carry the date range and box; `fill_sst_l4.py` exits with an error when more than 5%
(`--max-no-sst`) of tiles have no SST pixel. Repair: `cluster/seasonal_sst_refill.sbatch` deletes the tiles_sst_l4
files whose stored sst_valid_fraction is 0, reruns the fill (only those are rewritten) and the band means; then embed.
The R115/R116 numbers used round-1 tiles only (12 without SST, dropped) and are not affected.

**GOMECC4.** The 1,215 "Bio-GO-SHIP" training tiles include GOMECC4 (NOAA Gulf of Mexico and East Coast carbon
cruise, 53 tiles, 18.8–30.1° N, 97.6–79.6° W), one of the 16 cruises of the paper's model; the user notes it is a
different dataset from Bio-GO-SHIP. Figure: its dots are no longer drawn on the map; it is still in the reference set
and the distances. Candidate first test of "what happens when a dataset is added": hold it out, then add it back.
(Correction, later 2026-12-07: the user had not realised GOMECC4 is one of the cruises; it stays in, dots drawn again, R118.)

**Figure changes** (`figures/output/x10_coverage.png/pdf`, still round 1): season panel dropped (modest effect, kept in
words in R116); panels a map (GOMECC4 not drawn), b coast, c distance vs error.

**Not done (user, 2026-12-07):** the external errors in R116 are zero-shot (Bio-GO-SHIP model alone). The earlier
few-shot correction (10–20 samples per set, few_shot_external.py) absorbs the set-level technical offset; not applied
here, to be revisited with a more comprehensive approach once more data are downloaded.

## R118. Season effect in kilometres: one season moves a point as far in Granite space as ~790 km of same-day travel, about half of it day-to-day; refill not back yet; figure redone (2026-12-07; coverage project)

**Data check.** The files returned on 2026-12-07 (14:39) do not contain the refill. `tile_embeddings.npy/.csv`,
`tile_raw_features.csv`, `summary.json` (141.8 s) and `biogoship_tile_manifest_sst_l4.csv` are byte-identical to the
R117 copies; the new `sst_l4_log.csv` (25,249 rows) has no OSTIA value (`l4_centre_k` NaN) for the same 5,652 tiles.
A run of the fixed `fill_sst_l4.py` downloads OSTIA under new, dated names and would not leave them empty (or it stops
with the > 5% guard); so these files come from the broken final fill of the tiles job, and the refill + embed either
did not run or its outputs were not copied. Still needed: the tail of the refill .out (and `sacct` of both jobs).

**Clean subset used meanwhile.** `granite_cluster_check.load_x10` now takes SST validity of round-1 tiles also from
`round1_backup/sample_embeddings.csv`: 2,756 round-1 tiles marked "none" in the new manifest had SST in round 1, and
their embeddings are byte-identical (checked, 20,586 shared tiles, max abs difference 0.0). Tiles kept: 22,336 of
25,229 (round 1 with SST 20,574; new tries with SST 1,762); left out 2,893 (12 round-1 tiles never had SST; 2,881 new
tiles embedded with an empty SST channel). Per group and season: band 3,661 / 3,697 / 3,905 / 4,023, offshore
1,768 / 1,802 / 1,673 / 1,807 (DJF / MAM / JJA / SON).

**R116 rerun on the 22,336 tiles** (`scripts/coverage_distance.py`; was round 1 only, 20,574 tiles):
- Bio-GO-SHIP leave-cruise-out d: quartiles 5.171 / 6.914 / 9.302, p90 11.544 (R116 11.565). Expected error at the BGS
  median d 0.0298, at p90 0.0931 (flat beyond; BGS max d 41.92). Observed BGS median error 0.0420. Spearman(d, error)
  0.462; median error beyond p90 0.0683 vs within 0.0390.
- External sets, zero-shot (n; median d; share beyond p90; median error vs expected; ratio; rho):

| Set | n | median d | beyond p90 | error | expected | ratio | Spearman(d, err) |
|---|---:|---:|---:|---:|---:|---:|---:|
| EMO BON | 63 | 12.12 | 0.603 | 0.3090 | 0.0931 | 3.32 | 0.038 |
| JGI other sites | 9 | 9.73 | 0.111 | 0.3454 | 0.0931 | 3.71 | 0.600 |
| Monterey Bay | 38 | 9.10 | 0.000 | 0.6393 | 0.0842 | 7.60 | 0.503 |
| Tara Pacific | 79 | 5.39 | 0.063 | 0.0347 | 0.0245 | 1.41 | 0.027 |
| All external | 189 | 9.08 | 0.233 | 0.2002 | 0.0842 | 2.38 | 0.537 |

  Spearman expected vs observed 0.610; median error beyond p90 0.3186 (n 44) vs within 0.1005 (n 145).
- X10 beyond p90: 0.109 of tiles, area-weighted 0.056; area-weighted median expected error 0.0298. Coastal 0.139
  (median d 7.517, expected error 0.0372), open 0.055 (6.537, 0.0298).
- By distance to the coast (tiles; share beyond p90; median expected error): 0-10 km 1,010, 0.3723, 0.0931; 10-25
  2,735, 0.2307, 0.0662; 25-50 4,202, 0.1314, 0.0382; 50-100 7,422, 0.0776, 0.0372; 100-300 1,782, 0.0539, 0.0298;
  300-1,000 3,495, 0.0441, 0.0298; > 1,000 1,690, 0.0296, 0.0298.
- Beyond p90 by stratum and season (DJF / MAM / JJA / SON): coastal 0.133 / 0.131 / 0.156 / 0.135; open 0.071 / 0.045 /
  0.054 / 0.049. Latitude x hemisphere x season table in `distance_x10_ostia/summary.txt` (S 0-23.5 JJA 0.158, SON 0.140;
  S 40-70 JJA 0.082 vs 0.023-0.036; N 40-70 MAM 0.082 vs 0.118-0.130).
- 5° cells with ≥ 5 tiles: 809 (was 773).

**Season effect as a distance** (`scripts/season_distance.py`; replaces the season table as a figure, user idea
2026-12-07). Same Granite space (X10 scaler + PCA, 32 PCs). Same-day pairs: all pairs of tiles with the same UTC date
(435,411), binned by separation of the tile centres. Bands: same point, other season (first try of each season;
24,445 pairs) and same point, same season, other clear day (tries 2-3; 471 pairs). 95% intervals: bootstrap over
anchors (500 draws). Crossing: log-linear interpolation of km between bin medians.

| Same-day separation | < 50 km | 50-100 | 100-250 | 250-500 | 500-1k | ≥ 1k |
|---|---:|---:|---:|---:|---:|---:|
| median separation (km) | 34 | 77 | 176 | 361 | 697 | 8,329 |
| median Granite distance | 4.83 | 7.46 | 9.86 | 12.10 | 16.27 | 31.71 |
| 95% CI | 4.57-5.04 | 7.12-7.84 | 9.44-10.23 | 11.59-12.59 | 15.50-17.02 | 31.08-32.36 |
| pairs | 9,691 | 20,974 | 72,633 | 85,143 | 92,528 | 154,441 |

| Band | median (95% CI) | pairs | crossing km (95% CI) |
|---|---:|---:|---:|
| same point, other season | 17.03 (16.35-17.61) | 24,445 | 787 (692-886) |
| same point, same season, other day | 12.42 (10.86-14.07) | 471 | 379 (245-507) |

By latitude of the point (|lat|; same-day pairs with both tiles in the band; curve < 50 ... ≥ 1k):

| | 0-23.5 | 23.5-40 | 40-70 |
|---|---|---|---|
| curve | 5.16, 7.82, 10.38, 12.85, 16.46, 28.02 | 5.40, 8.62, 11.62, 14.61, 22.27, 30.34 | 3.68, 5.97, 7.31, 8.68, 11.29, 19.32 |
| other season | 16.07 (15.34-16.73), n 14,044 | 22.07 (20.87-23.45), n 5,571 | 14.31 (13.09-15.72), n 4,814 |
| crossing km | 652 (568-768) | 661 (565-1,083) | 1,483 (997-2,474) |
| same season, other day | 14.75 (12.73-17.05), n 261 | 13.66 (11.07-18.75), n 77 | 8.61 (6.78-11.82), n 123 |
| crossing km | 512 (355-839) | 279 (139-508) | 350 (109-761) |

Coastal pairs only: curve 4.85, 7.73, 10.27, 12.55, 15.84, 31.63; other season 17.30 (crossing 872 km), same season
other day 12.45 (343 km). Open only: curve 4.40, 6.03, 7.92, 10.62, 14.94, 30.43; other season 16.33 (821 km), same
season other day 12.26 (454 km).

Reading:
- One season moves a point as far in Granite space as ~790 km of travel on one day (coastal ~870, open ~820).
- About half of that is there already between two clear days of the same season (~380 km): overpass geometry, glint,
  weather and short-term ocean change, not the seasonal cycle. The "other season" pairs also span years (2019-2024).
- 40-70°: in absolute terms a season moves a point less than in the tropics (14.3 vs 16.1), but same-day water there
  differs less with distance, so one season equals ~1,500 km; the subpolar seasonal signal is the largest relative to
  geography, and day-to-day noise (8.6) is the smallest share of it. 23.5-40° has the largest absolute season distance
  (22.1). The "same season, other day" pairs are few (471) and come from anchor-seasons that needed a retry (cloudier).

**Figure** (`scripts/x10_coverage_figure.py` -> `figures/output/x10_coverage.png/pdf`, 22,336 tiles): a map (GOMECC4
dots drawn again: it is one of the paper's 16 cruises, user 2026-12-07), b coast, c distance vs error (legend below),
d season effect (pooled curve with both bands; latitude split in the table above).

## R119. Adding samples, step 1: a marker-gene profiler (SingleM, GTDB) instead of the KO pipeline; test on the public Bio-GO-SHIP libraries (2026-12-07; coverage project; set up, not run)

**Decision (user, 2026-12-07).** New read sets will not go through the Bio-GO-SHIP KO pipeline (mapping to the 605 GB
reference and KO counting: slow, and more than the coverage project needs). Instead, a marker-gene profiler with GTDB
taxonomy on raw reads, built for cross-study comparison. Bio-GO-SHIP is reprocessed with the same profiler so all sets
share one currency, after a check that the new profiles predict as well as the current ones. Data sources come after
(faired_database.md in the outer repo; criteria to be set: after 2016 for Granite, surface, location and date, enough
samples per study to calibrate).

**Profiler: SingleM** (wwood/singlem; default metapackage of the installed version, GTDB release logged by the setup
job). Chosen over mOTUs: native GTDB taxonomy (the Bio-GO-SHIP reference's prokaryote names are already GTDB, e.g.
Prochlorococcus_A, AG-339-G14), works on raw reads without trimming, and places reads from lineages with no reference
genome at the deepest supported rank. It also gives the share of reads from Bacteria + Archaea (`microbial_fraction`).

**What a prokaryote-only profiler loses.** Eukaryotes are 0.2% of the genus reads behind the joint k = 8 states
(median per row: Bio-GO-SHIP 0.002, EMO BON 0.013, JGI 0.002, Tara Pacific 0.001; 423 of 5,395 genera; viruses 15 genera,
≈ 0). So the states can be rebuilt from SingleM; Micromonas (0.037 of state 2) and Ostreococcus (0.031 of state 7) drop
out. Per-taxon eukaryote targets (R77: Eukaryota domain share R² 0.549, Mamiellophyceae 0.363) are not covered; the
microbial fraction is the closest proxy (to be checked against the domain split C).

**Test set** (`scripts/build_bgs_public_set.py` → `data/external/biogoship_public/{samples.csv, reads/runs.csv}`): every
KO-target library in SRA (PRJNA656268, ENA filereport 2026-11-30), paired:

| Cruise | KO-target libraries | public |
|---|---:|---:|
| AE1319-2013 | 13 | 13 |
| AMT28-2018 | 62 | 62 |
| BVAL46-2011 | 12 | 12 |
| C13.5/A13.5-2020 | 249 | 249 |
| I07N-2018 | 235 | 235 |
| I09N-2016 | 239 | 239 |
| NH1418-2014 | 23 | 23 |
| P18-2016 | 102 | 102 |
| A13.5-2024, A16N-2023, GOMECC4, HLY2202-2022, I05-2023, I08S-2024, I09N-2025, P02-2022 | 131, 203, 172, 164, 160, 28, 102, 123 | 0 |

935 libraries = 935 samples (one library each, all of the sample's libraries); 1.60 TB gzipped fastq; read pairs median
11.3 M (10-90% 5.5-21.7 M); NovaSeq 6000 897, HiSeq 4000 38. Pilot: the 16 R92 libraries (`biogoship_check`, reads
probably still on Morrill). The NovaSeq X cruises (1,083 KO-target libraries) need raw files from the Bio-GO-SHIP team
for the full reprocess.

**Comparison plan** (once the profiles are back; same 935 samples, their main-model tiles, 8 cruises held out in turn):
1. Agreement per library: SingleM genus shares vs the current genus reads (KO-mapped, cov50, as joint_nmf), on matched
   GTDB names (release differences reported); share of each side's reads in matched genera.
2. Predictability, Granite (32 PCs, ridge, cv penalty, leave-cruise-out as R77): per-genus CLR R² for genera in ≥ 90%
   of samples; the k = 8 states rebuilt from each source on the same tiles (Hellinger NMF), state R² and residuals;
   the microbial fraction vs the eukaryote : prokaryote split.
3. Proposed bar for "no resolution lost": median genus R² and pooled state R² within 0.02 of the current pipeline (or
   inside the spread over held-out cruises). To be confirmed by the user.

**Jobs** (CLUSTER.md X11): `cluster/setup_singlem_env.sbatch` (service: env + metapackage), `cluster/download_reads.sbatch`
with `SETS=biogoship_public` (service, 1.6 TB, resumable), `cluster/singlem_profile.sbatch` (morrill array; `--list`,
`--status`; `DELETE_FASTQ=1` frees each run's reads after its profile).

**Setup done** (job 94518, 2026-12-07): SingleM 0.21.4; metapackage S6.5.0.GTDB_r232.metapackage_20260319 (GTDB R232,
9.7 GB). Scratch: 455 T, 283 T free. Download job 94526 (https, PARALLEL=4): ENA refused or reset connections
(curl 7 on port 443, curl 56); to be resubmitted over FTP with 2 parallel transfers.

**Pilot** (job 94564, 16 R92 libraries, 16 threads each): e.g. SRR13122166, 9.09 Gbp: `pipe` 1,711 s, `microbial_fraction`
44 s (≈ 190 s per Gbp). Public set: 935 runs, 3,581.6 Gbp (median 3.41, max 12.9 Gbp) → ≈ 187 task-hours at 16 threads,
longest run ≈ 0.7 h; 40 tasks ≈ 5 h once the reads are in.

**Pilot back** (all 16 R92 libraries; `data/external/biogoship_check/singlem/`): `pipe` 911-2,941 s per run, 140-559 s
per Gbp (median 308): the full set is ≈ 306 task-hours at 16 threads (≈ 8 h with 40 tasks; longest run ≈ 1.1 h).
SingleM's Bacteria + Archaea read fraction is 12.0-51.0% and falls as the eukaryote : prokaryote split C rises
(Spearman −0.544, n 16; P18 libraries monotonic from 41.7% at C −3.44 to 12.0% at C +0.48).

| Run | Sample | Prokaryote read % | C | Gbp | pipe s |
|---|---|---:|---:|---:|---:|
| SRR12479694 | I9N2016_040R07M | 34.37 | −4.99 | 3.80 | 2,127 |
| SRR12480350 | I7N2018_032GS | 43.83 | −4.21 | 1.99 | 911 |
| SRR12479653 | P182016_024 | 41.68 | −3.44 | 2.35 | 1,120 |
| SRR12479903 | P182016_088 | 20.47 | −2.64 | 3.02 | 1,251 |
| SRR12479900 | P182016_091 | 20.82 | −1.88 | 3.35 | 1,048 |
| SRR12480117 | P182016_101 | 19.10 | −0.91 | 4.26 | 1,442 |
| SRR12480118 | P182016_100 | 16.85 | −0.72 | 4.82 | 1,460 |
| SRR12480113 | P182016_105 | 11.96 | +0.48 | 3.37 | 1,413 |
| SRR12480093 | I9N2016_142 | 33.35 | −4.73 | 9.11 | 2,941 |
| SRR12480237 | I9N2016_088 | 39.08 | −4.65 | 12.15 | 2,241 |
| SRR12480236 | I9N2016_089 | 43.26 | −4.68 | 12.24 | 2,165 |
| SRR13122166 | C132020_195 | 31.08 | −4.19 | 9.09 | 1,711 |
| SRR12479814 | AMT2018_047 | 51.01 | −4.15 | 10.72 | 2,067 |
| SRR12480362 | I7N2018_022GS | 39.82 | −3.98 | 9.24 | 2,102 |
| SRR13122249 | C132020_121 | 37.06 | −3.86 | 9.68 | 1,950 |
| SRR12479745 | AMT2018_007 | 48.77 | −3.71 | 12.16 | 1,709 |

## R120. X10 complete after the SST refill: all coverage results hold on 25,214 tiles; season = ~810 km of same-day travel (2026-12-07; coverage project)

**Data check** (refill + embed back 2026-12-07, 19:55; copied to `data/external/seasonal_reference/{embeddings_sst_l4/,
manifests/biogoship_tile_manifest_sst_l4.csv, sst_l4_log.csv}`). 25,249 tiles × 512, all finite (embedding 131.8 s).
SST: `ostia` 25,234, `none` 15 (was 5,652); all offsets `default`; no OSTIA in the log for the same 15. Best tiles with SST:
25,214 of 25,229. Against the broken copy: the 2,878 retry tiles that had no SST have new embeddings; the 19,580 tiles that
had SST are byte-identical; of the 2,771 previously marked none and unchanged, 2,756 are round-1 tiles whose files always
had SST, 15 still have none. All 20,586 round-1 tiles identical to round1_backup (max abs difference 0.0).
Tiles per group and season (DJF / MAM / JJA / SON): band 4,145 / 4,310 / 4,292 / 4,312; offshore 2,091 / 2,095 / 1,950 /
2,019 (coastal 16,038, open 9,176).

**Coverage distance** (`scripts/coverage_distance.py`, 25,214 tiles): Bio-GO-SHIP leave-cruise-out d quartiles 5.170 /
6.922 / 9.321, p90 11.564. Expected error at the BGS median d 0.0298, at p90 0.0931 (flat beyond; BGS max d 42.05);
observed BGS median 0.0420; Spearman(d, error) 0.462; median error beyond p90 0.0683 vs within 0.0390.

| Set | n | median d | beyond p90 | error | expected | ratio | Spearman(d, err) |
|---|---:|---:|---:|---:|---:|---:|---:|
| EMO BON | 63 | 12.18 | 0.603 | 0.3090 | 0.0931 | 3.32 | 0.031 |
| JGI other sites | 9 | 9.76 | 0.111 | 0.3454 | 0.0931 | 3.71 | 0.600 |
| Monterey Bay | 38 | 9.10 | 0.000 | 0.6393 | 0.0852 | 7.51 | 0.503 |
| Tara Pacific | 79 | 5.41 | 0.063 | 0.0347 | 0.0274 | 1.27 | 0.026 |
| All external | 189 | 9.09 | 0.233 | 0.2002 | 0.0852 | 2.35 | 0.536 |

Spearman expected vs observed 0.611; median error beyond p90 0.3186 (n 44) vs within 0.1005 (n 145).
X10 beyond p90: 0.106 of tiles, area-weighted 0.055; area-weighted median expected error 0.0298. Coastal 0.136 (median d
7.499, expected 0.0373); open 0.054 (6.552, 0.0298).

| Distance to coast (km) | 0-10 | 10-25 | 25-50 | 50-100 | 100-300 | 300-1,000 | > 1,000 |
|---|---:|---:|---:|---:|---:|---:|---:|
| tiles | 1,129 | 3,060 | 4,703 | 8,263 | 2,048 | 4,043 | 1,968 |
| beyond p90 | 0.3570 | 0.2261 | 0.1284 | 0.0773 | 0.0566 | 0.0430 | 0.0279 |
| median expected error | 0.0931 | 0.0681 | 0.0373 | 0.0314 | 0.0298 | 0.0298 | 0.0298 |

Beyond p90 by stratum and season (DJF / MAM / JJA / SON): coastal 0.131 / 0.125 / 0.156 / 0.133; open 0.067 / 0.043 /
0.057 / 0.049. By latitude band x hemisphere: N 0-23.5 0.123 / 0.103 / 0.096 / 0.083; S 0-23.5 0.115 / 0.094 / 0.151 /
0.138; N 23.5-40 0.131 / 0.133 / 0.133 / 0.136; S 23.5-40 0.082 / 0.112 / 0.103 / 0.084; N 40-70 0.112 / 0.079 / 0.139 /
0.112; S 40-70 0.023 / 0.032 / 0.070 / 0.023 (70-90: too few tiles). 5° cells with ≥ 5 tiles: 836; share ≥ 0.4 in 53.

**Season effect** (`scripts/season_distance.py`; pairs: same day 508,868; same point other season 29,148; same point same
season other day 1,404):

| Same-day separation | < 50 km | 50-100 | 100-250 | 250-500 | 500-1k | ≥ 1k |
|---|---:|---:|---:|---:|---:|---:|
| median separation (km) | 34 | 77 | 176 | 361 | 700 | 8,472 |
| median Granite distance | 4.83 | 7.44 | 9.82 | 12.06 | 15.94 | 31.96 |
| 95% CI | 4.58-5.04 | 7.13-7.80 | 9.43-10.18 | 11.58-12.50 | 15.19-16.64 | 31.43-32.50 |
| pairs | 10,835 | 23,503 | 81,846 | 96,049 | 107,402 | 189,232 |

| | all | 0-23.5 | 23.5-40 | 40-70 |
|---|---|---|---|---|
| same-day curve | as above | 5.22, 7.87, 10.47, 12.84, 15.96, 28.32 | 5.33, 8.42, 11.26, 14.33, 22.49, 30.15 | 3.64, 5.92, 7.25, 8.57, 11.27, 19.16 |
| other season | 16.86 (16.22-17.43), n 29,148 | 16.11 (15.39-16.72), n 16,732 | 22.18 (21.05-23.56), n 6,409 | 13.74 (12.73-15.06), n 5,978 |
| = km same day | 807 (718-895) | 723 (607-844) | 657 (570-1,076) | 1,312 (971-1,996) |
| same season, other day | 12.57 (11.62-13.67), n 1,404 | 14.81 (14.00-16.06), n 753 | 13.84 (11.09-17.16), n 251 | 9.14 (8.02-10.32), n 383 |
| = km same day | 394 (321-474) | 550 (452-752) | 311 (166-446) | 415 (251-542) |

Coastal: curve 4.87, 7.70, 10.21, 12.40, 15.44, 31.90; other season 17.17 (902 km); same season other day 13.15 (420 km).
Open: curve 4.28, 6.00, 7.92, 10.65, 14.96, 31.01; other season 16.12 (791 km); same season other day 12.09 (442 km).
Reading unchanged from R118: one season ≈ 810 km of same-day travel, about half of it (≈ 390 km) already between two clear
days of the same season; 40-70° one season ≈ 1,300 km.

**Figure** `figures/output/x10_coverage.png/pdf` redrawn on the 25,214 tiles (panels as R118).

## R121. Adding samples, step 2: candidate studies in the FAIRe database (metagenomes and metabarcoding), by coverage gap (2026-12-07; coverage project)

**Criteria (user, 2026-12-07)** (`scripts/faire_candidates.py`, `scripts/faire_ena_strategy.py`; export
`fair_ocean_agent/data/snapshots/faire_2026-12-04_strict`; outputs `data/external/faire_candidates/{samples.csv,
studies.csv, summary.txt, ena_strategy.csv}`): 2016 or later (Sentinel-3 OLCI; 1,502 samples before the archive start
2016-04-26 flagged), surface, coordinates and a full date; grouped by study; filter + extraction documented ("with") or
not ("without"); prioritised by coverage gaps (coastal, winter, high latitude). Metagenomes first, metabarcoding mapped
for planning.

**Sample filter** (study × sample rows; 494,044 rows, 5,055 studies, 445,653 runs in the export):

| Step | Rows left |
|---|---:|
| sample, not control | 490,664 |
| coordinates | 345,077 |
| full date (day) | 259,656 |
| 2016 or later | 156,910 |
| surface (≤ 10 m) or depth not given | 119,305 |
| water, not sediment / host / freshwater (env_medium, env_local_scale) | 88,509 |
| at sea, or ≤ 5 km inland of the Natural Earth 10 m coastline | 76,919 |
| runs in SRA / ENA / DDBJ (14,838 left out: GSA, JGI, ...) | 62,081 |
| left out by hand: PRJNA720393 (genome skimming of fish tissue, 1,079) | 61,002 |

Depth not given is a tier of its own (most samples without depth would otherwise be lost). Assay: projectMetadata
assay_type / target_gene; for studies with none or a mixed one, the runs' ENA library_strategy (21,328 runs queried;
AMPLICON → metabarcoding, WGS / WGA / OTHER with source METAGENOMIC → metagenome, as Tara Pacific; RNA-Seq or
METATRANSCRIPTOMIC → other). That settled 18,034 samples. Site-day = distinct coordinates (0.001°) and date: samples
sharing one share a tile. 61,002 rows in 1,013 studies, 11,939 site-days; 30.9% of rows are samples also listed under
another study (reanalyses, umbrella projects); 1,409 already used (Bio-GO-SHIP PRJNA656268, our Tara / EMO BON / JGI).
Counted once and without the used ones: 49,185 samples, 11,040 site-days.

Gap measures per sample: coastal ≤ 50 km; local winter (DJF north / JJA south, |lat| ≥ 23.5); |lat| ≥ 40; and the
share of X10 tiles beyond the Bio-GO-SHIP p90 in its 5° cell (R120; none where the cell has < 5 tiles, e.g. enclosed
bays). Study gap score = mean of the four.

**Unique samples (shared once, used ones out), by assay × depth × bucket** (shares of samples):

| Assay | Depth | Bucket | Samples | Site-days | Coastal | Winter | High lat | Cell gap |
|---|---|---|---:|---:|---:|---:|---:|---:|
| metagenome | surface | with | 2,798 | 545 | 0.932 | 0.003 | 0.937 | 0.136 |
| metagenome | surface | without | 50 | 38 | 0.820 | 0.080 | 0.300 | 0.289 |
| metagenome | not given | with | 142 | 26 | 0.993 | 0.014 | 0.021 | 0.410 |
| metagenome | not given | without | 1,616 | 401 | 0.805 | 0.070 | 0.495 | 0.170 |
| metabarcoding | surface | with | 11,201 | 3,063 | 0.850 | 0.107 | 0.301 | 0.228 |
| metabarcoding | surface | without | 7,936 | 2,752 | 0.875 | 0.088 | 0.660 | 0.222 |
| metabarcoding | not given | with | 6,054 | 808 | 0.912 | 0.065 | 0.364 | 0.117 |
| metabarcoding | not given | without | 16,571 | 3,086 | 0.898 | 0.115 | 0.240 | 0.128 |
| other | surface | with | 403 | 94 | 0.749 | 0.045 | 0.087 | 0.198 |
| other | surface | without | 633 | 221 | 0.613 | 0.131 | 0.191 | 0.231 |
| other | not given | without | 1,781 | 485 | 0.677 | 0.064 | 0.331 | 0.109 |

Site-days (unique): metabarcoding 9,443 (coastal 7,588, winter 1,159, high latitude 3,955, all three 442); metagenome 895
(668, 50, 542, 25); other 702 (462, 62, 245, 10). **Winter is the scarcest gap in both kinds of data.**

Studies with ≥ 20 site-days (study rows; samples; site-days): metagenome surface-with 5 (1,847; 523), not-given-with 1
(933; 895 = Bio-GO-SHIP itself), not-given-without 7 (1,137; 629); metabarcoding surface-with 44 (7,108; 2,773),
surface-without 32 (5,127; 2,529), not-given-with 11 (1,530; 487), not-given-without 48 (16,639; 4,927).

**Metagenome candidates** (≥ 15 site-days; study row, depth tier, bucket, samples / site-days / sites; gap shares):

| Project | Where, when | Tier, bucket | Samples / site-days / sites | Coastal / winter / high lat / cell gap | Note |
|---|---|---|---|---|---|
| PRJNA894514 | West Antarctic Peninsula (Palmer LTER), 2016-01 to 2024-04 | surface, with | 1,231 / 370 / 139 | 0.90 / 0.00 / 1.00 / 0.00 | largest new set; summer only (D, M, S) |
| PRJEB107967 (two study rows) | 27° S to 47° N, 2016-05 to 2018-08 | not given, without | 333 / 220 / 165 and 290 / 200 / 151 | 0.80 / 0.05 / 0.00 / 0.05 | SAMEA samples with no geo / medium in the export: check what it is |
| PRJEB52328 | 26° S to 38° N, 2016-07 to 2018-06 | not given, without | 50 / 48 / 48 | 0.32 / 0.02 / 0.00 / 0.04 | as above; 62% already used |
| PRJNA729490 | Comau fjord, Chile, 2017-06 to 2019-04 | not given, without | 88 / 47 / 14 | 1.00 / 0.49 / 1.00 / 0.33 | best gap score (0.71): coastal, winter, subpolar |
| PRJNA785333 | Porcupine Abyssal Plain, 2018-08 to 2021-05 | surface, with | 69 / 47 / 42 | 0.00 / 0.00 / 1.00 / 0.00 | open NE Atlantic |
| PRJEB12234 | Monterey Bay, 2016-09 to 2016-11 | surface, with | 437 / 42 / 2 | 1.00 / 0.00 / 0.00 / 0.00 | 2 sites; 14% already in our JGI Monterey set |
| PRJNA853328 | California, 2018-06 to 2019-06 | surface, with | 76 / 37 / 35 | 1.00 / 0.00 / 0.00 / 0.00 | long vs short read comparison |
| PRJNA1337588 | Kuantan, Malaysia, 2023-05 to 2024-09 | not given, without | 20 / 20 / 5 | 1.00 / 0 / 0 / 0.40 | |
| PRJNA797266 | (viral time series) | surface, with | 17 / 17 / 3 | | |
| no project id (4 study rows) | North Sea; Deception Bay; Israel coast | | 27-66 site-days | | samples shared with other studies (reanalyses): resolve to the source study |

Bio-GO-SHIP itself (PRJNA656268, 933 samples / 895 site-days) is in the export and flagged as used.

**Metabarcoding, surface, with filter + extraction, top by gap score** (≥ 20 site-days; site-days, gap score): NE U.S.
Shelf PRJNA1170325 (91; 0.72), Western Channel L4 PRJNA865278 (91; 0.69), Mediterranean PRJEB107656 (57; 0.59), New York
PRJNA358446 (214; 0.57), German Bight / North Sea PRJEB68222 (61; 0.52), Yalujiang estuary PRJNA782015 (33; 0.48),
New Jersey PRJNA638560 (161; 0.47), Newfoundland Shelf PRJNA803249 (32; 0.46), Hudson Bay PRJNA627250 (42; 0.44),
Chukchi Sea PRJNA1371680 (42; 0.40), Avoca, Australia PRJNA884124 (202; 0.36). Target genes in studies with ≥ 20
site-days: 16S (≈ 47), 18S (≈ 26), 12S (9), ITS (5), COI (3). Full list: `studies.csv`.

**Reading.**
- After 2016, with surface depth and runs, public water metagenomes are few: ~900 site-days outside Bio-GO-SHIP, about
  60% of them in one Antarctic summer time series. The large ocean metagenome surveys (Tara Oceans, Malaspina,
  bioGEOTRACES, Ocean Sampling Day) predate 2016. Metabarcoding is ten times larger (9,443 site-days) and covers the same
  gap types (88% coastal, 42% high latitude).
- Winter is scarce in both (metagenome 50 site-days, metabarcoding 1,159). The Comau fjord set is the one metagenome
  study with real winter coverage.
- Studies with no project id and samples shared with others are reanalyses; they are kept in the table but should be
  traced to their source study before use.
- Granite cells are missing for many enclosed bays and estuaries (X10 has < 5 tiles there): the cell gap is blank, and
  a tile must still be ≥ 80% clear open water for such samples.

## R122. Adding samples, step 3: reanalysis studies removed, assay from ENA runs, first new metagenome set, Bio-GO-SHIP's own 16S amplicons for harmonization (2026-12-07; coverage project)

**Decisions (user, 2026-12-07).** Depth not given counts (very likely surface). Start at ≥ 20 site-days per study (expand
in a second pass). Metagenomes first; metabarcoding only where it overlaps Bio-GO-SHIP, to start the harmonization.
Remove reanalysis projects. Order: (1) Bio-GO-SHIP SingleM check, (2) SingleM on the external sets (Tara Pacific,
EMO BON, JGI), (3) download and profile the new metagenomes, in parallel (4) align a metabarcoding set with Bio-GO-SHIP.

**PRJEB107967 and PRJEB52328 are Tara Pacific** (ENA, 2026-12-07). PRJEB107967: "Long-read metagenomic and
metatranscriptomic datasets from marine nano and microplankton", Genoscope, first public 2026-03-05, 10 runs (PacBio
Revio WGS and PromethION RNA-Seq) of Tara Pacific open-ocean samples (`TARA_SAMPLE_2016…_O-SRF`); the export hangs ~330
Tara Pacific samples on it. PRJEB52328: Tara Pacific 16S amplicons of reef seawater (1,119 runs, NovaSeq).

**ENA run metadata for all candidate runs** (`scripts/faire_ena_strategy.py` → `ena_runs.csv`, 67,971 runs: study,
sample, library strategy / source / layout, instrument, reads, fastq links and MD5). Strategy × source: AMPLICON
METAGENOMIC 43,327, AMPLICON GENOMIC 11,079, WGS METAGENOMIC 4,973, OTHER METAGENOMIC 2,204, RNA-Seq METATRANSCRIPTOMIC
1,258, WGA OTHER 1,018, WGS GENOMIC 851, AMPLICON OTHER 547, AMPLICON TRANSCRIPTOMIC 509, RNA-Seq METAGENOMIC 368, not in
ENA 282. The assay of every sample now comes from its runs (61,002 of 62,081); 4,149 samples have more than one kind of
run and count under each. This corrects FAIRe labels: Palmer LTER (PRJNA894514, 370 site-days, listed as metagenome in
R121) is amplicons except 14 samples (OTHER METAGENOMIC).

**Reanalysis rule** (`scripts/faire_candidates.py`): a study with > 50% of its samples also under another study and
< 50% of them with runs in its own ENA project is a reanalysis and is dropped; then each sample is kept once, under the
study that owns its runs; project id from ENA where FAIRe has none. 42 studies (16,354 sample rows) dropped, 19 of them
with runs from ≥ 2 ENA projects. Rows 61,002 → 45,502 (each sample once, counted under each assay it has); 971 studies;
10,861 site-days; 1,836 already used.

| Assay | depth not given, with | not given, without | surface, with | surface, without | all |
|---|---:|---:|---:|---:|---:|
| metabarcoding | 6,337 | 10,495 | 11,416 | 7,576 | 35,824 |
| metagenome | 1,446 | 3,033 | 772 | 71 | 5,322 |
| other | 306 | 1,894 | 1,692 | 464 | 4,356 |

Studies with ≥ 20 site-days (studies; samples; site-days): metagenome surface-with 6 (283; 191), not-given-with 2 (966;
922, of which Bio-GO-SHIP 908 / 878), not-given-without 6 (1,414; 318); metabarcoding surface-with 33 (6,367; 2,523),
surface-without 29 (4,098; 2,134), not-given-with 9 (2,275; 1,254), not-given-without 35 (4,318; 1,523). Metagenome
samples not yet used: 4,410 in 982 site-days; in studies with ≥ 20 site-days: 13 studies, 1,769 samples, 530 site-days.

**First new metagenome set** (`scripts/build_faire_metagenome_set.py` → `data/external/faire_metagenomes/{samples.csv,
reads/runs.csv}`): of the 1,770 metagenome runs of those 13 studies, 983 are MiSeq single-end, 200 HiScanSQ, 173 MiSeq
paired, 29 + 26 other paired runs below 1 M read pairs (amplicons or tests labelled WGS) and 5 PacBio. Kept: Illumina,
paired, ≥ 1 M read pairs, studies still ≥ 20 site-days:

| Project | Where | Runs | Site-days | TB (full) | Instrument |
|---|---|---:|---:|---:|---|
| PRJNA729490 | Comau fjord, Chile (subpolar, half winter) | 88 | 47 | 0.223 | HiSeq 3000, NovaSeq 6000 |
| PRJEB54611 | Italy and other coasts, 23.7° S to 70.4° N, 2017-2024 | 60 | 46 | 1.044 | NovaSeq 6000, NextSeq 500 |
| PRJNA853328 | California coast, 2018-2019 | 67 | 36 | 0.238 | HiSeq 4000, MiSeq |
| PRJEB107656 | Mediterranean, 41.67° N (one site, 2016-2020) | 32 | 32 | 0.545 | NovaSeq 6000 |
| PRJNA785333 | Porcupine Abyssal Plain | 31 | 27 | 0.068 | HiSeq 4000, NovaSeq 6000 |
| PRJNA222777 | Chesapeake Bay | 33 | 22 | 0.069 | HiSeq 2500 |
| PRJNA1337588 | Kuantan, Malaysia | 21 | 20 | 0.117 | NovaSeq 6000 |

332 runs, 331 samples, 230 site-days; 2.30 TB full, read pairs median 23.0 M (10-90% 7.9-260.7 M); ≈ 0.65 TB and
1,267 Gbp at a 20 M-pair cap. Dropped by the run filters: PRJNA1256529 (Taiwan, 222 HiScanSQ runs, 9 GB in all),
PRJNA388333, PRJNA362761, PRJNA579235 (tiny runs), PRJEB27458 (San Diego, MiSeq single-end).

**Metabarcoding overlapping Bio-GO-SHIP** (`scripts/faire_bgs_overlap.py`; 1,977 Bio-GO-SHIP KO-target samples with
position and date, 16 cruises; FAIRe samples of any year, depth ≤ 30 m or not given, not PRJNA656268). Within 50 km and
3 days: none. Within 100 km and 15 days: 47 FAIRe samples in 4 studies near 2 Bio-GO-SHIP samples (P18 off Southern
California, P02 off Japan). Within 200 km and 30 days: 117 samples in 9 studies near 7 Bio-GO-SHIP samples (files
`bgs_overlap_*.csv` are from this widest run). No external set lines up with Bio-GO-SHIP.

**Bio-GO-SHIP has its own amplicons** (PRJNA656268, ENA): 1,436 AMPLICON runs (PCR, median 50,511 reads) besides 971 WGS:
nifH 971 and **16S 465** (MiSeq, paired; I07N-2018 250, I09N-2016 215). **443 of the 465 16S samples also have a public
metagenome** in the 935-library set (I07N 229, I09N 214): the same water, both methods. Run list
`scripts/build_bgs_16s_set.py` → `data/external/biogoship_16s/` (2.4 GB). This is the harmonization test bed: 16S
genus profile vs SingleM genus profile on the same samples, then whether a 16S-derived profile carries the same Granite
skill.

**Jobs**: CLUSTER.md X12.

## R123. SingleM pipeline check on what is profiled; 16S amplicon job for the harmonization test (2026-12-08; coverage project)

**Status reported (user, 2026-12-08).** Bio-GO-SHIP's 16S runs are downloaded (465 runs; the download log reported
1,752 files verified across lists, all 930 of this list, and 3 failed transfers in that run). The external sets (Tara
Pacific, EMO BON, JGI) have finished SingleM. biogoship_public is still downloading and profiling with
`DELETE_FASTQ=1`, so a profiled run's reads are gone. The user asked to double-check that the pipeline is sound before
more reads are deleted.

**Check script** (`scripts/singlem_check.py <set>`; on Morrill: `SETS=... bash cluster/singlem_profile.sbatch --check`; or locally
on a tar) writes `data/results/singlem_check/<set>_{runs.csv, summary.txt}`. Per run it reports:
- status: profiled, failed or not started;
- Bacteria + Archaea read %, and SingleM's warning;
- markers with hits, and the number of OTUs;
- prokaryote coverage, and the share placed at genus or deeper;
- seconds per Gbp, and error lines in `pipe.log`;
- flags: no smf; read fraction < 5%; markers < 80% of the median; genus-or-deeper < 50%; coverage < 20% of the median.

Where the KO pipeline's per-library genus reads exist (the `ko_by_taxon` stash, or `ko_pipeline/cov50` for external
sets), it also measures agreement, on prokaryote genera only, with names matched with GTDB suffixes dropped:
- each side's share in matched genera;
- Spearman of log shares;
- Bray-Curtis on matched genera.

**Pilot (16 R92 libraries, `biogoship_check`), all profiled:**

| Measure | median (10-90%) |
|---|---|
| Bacteria + Archaea read % | 35.7 (18.0-46.3) |
| markers with hits (of 59) | 59 (59-59) |
| OTUs | 14,596 (3,307-23,233) |
| placed at genus or deeper | 0.89 (0.79-0.93) |
| pipe s per Gbp | 308 (181-467) |
| SingleM share in genera matched to KO genera | 0.90 (0.85-0.97) |
| KO-read share in genera matched to SingleM genera | 0.89 (0.83-0.94) |
| genera matched | 86 (22-108) |
| Spearman of log genus shares, SingleM vs KO | 0.82 (0.77-0.92) |
| Bray-Curtis on matched genera | 0.13 (0.09-0.25) |

No SingleM warnings and no error lines. One flag: P182016_105 has coverage < 20% of the median, which is the most
eukaryote-rich library (12.0% prokaryote reads, C +0.48), so the flag is expected and not a fault. The lowest Spearman
values are 0.75-0.81 (I09N-2016 ×4, C13.5 ×1).

By section, median Spearman: P18 0.90 (n 6), I07N 0.86, AMT28 0.82, C13.5 0.82, I09N 0.78 (n 4). So at the genus level
SingleM ranks the same genera as the KO pipeline. Shares differ as expected, because KO reads weight a genus by gene
content and SingleM by marker coverage. Whether this costs prediction skill is the R119 Granite test, which needs the
full set.

**Insurance for runs whose reads are deleted.** `singlem_profile.sbatch` now also writes SingleM's archive OTU table
(`archive.json.gz`), which `singlem renew` can re-classify against a later metapackage without the reads. This applies
to new submissions only; runs already profiled have the plain OTU table, which keeps every marker sequence and its
count. What the reads would still be needed for:
- eukaryote or 18S content beyond the microbial fraction (R119: not covered by design);
- metagenomic 16S (miTags) to compare directly with the amplicons;
- a different profiler.

Scratch has 283 TB free, and the whole public set is 1.6 TB. Recommendation: drop `DELETE_FASTQ` for the rest of
biogoship_public until the R119 test passes. Only the runs already deleted would need downloading again, and only if the
test fails.

**16S amplicon job** (`cluster/amplicon_16s.sbatch`, helpers `scripts/amplicon_16s.py`):
1. MODE=setup (service): conda env `amplicon` (cutadapt, vsearch, pandas, pigz); the GTDB SSU (`ssu_all`) of the
   SingleM metapackage's release (r232) if published, else the latest, converted to SINTAX; SILVA 138.2 (the DADA2
   toGenus trainset, Zenodo 14169026), converted to SINTAX.
2. Run (morrill, 16 threads):
   1. primer pair detected from the reads (first 5,000 pairs of 20 runs; candidates 515F-Y, 515F, 341F, 27F / 926R,
      806R-B, 806R, 785R, 907R, 1492R; at least 50% of reads required). This is needed because the runs are MiSeq 2×300
      and the primers are not recorded in the run metadata.
   2. Per run: cutadapt (forward primer required in R1 and reverse primer in R2; read-through of the opposite primer
      trimmed; untrimmed pairs dropped; error rate 0.12; length ≥ 100), then vsearch merge (overlap ≥ 20, ≤ 10
      mismatches), then a filter (expected errors ≤ 1, length ≥ 200, no Ns).
   3. Pooled: dereplicate (≥ 2 copies), UNOISE3 (minsize 8, alpha 2), uchime3 de novo, then reads mapped back at 97% →
      ASV table.
   4. SINTAX at a 0.8 cutoff: GTDB for genus names; SILVA flags chloroplast, mitochondria and Eukaryota (18S), which
      are removed and counted.
   5. Outputs: `data/external/<set>/amplicon/{primers.tsv, asvs.fa, asv_table.tsv.gz, asv_taxonomy.tsv,
      genus_shares.csv.gz, read_steps.tsv, summary.txt, sintax_*.tsv}`.

The helper was tested on synthetic reads and tables (primer detection; SINTAX header conversion; organelle and
eukaryote removal; genus shares). The shell part is untested until the cluster run.

**Next, once the amplicon tables are back:**
- 16S genus shares vs SingleM genus shares on the 443 paired samples, using the same metrics as above;
- then whether 16S genus profiles carry the same Granite skill (leave-cruise-out, I07N vs I09N).

**Jobs**: CLUSTER.md X13.

**Check on Morrill (user, 2026-12-08; `singlem_profile.sbatch --check`).** Agreement can only be measured where the
KO-pipeline genus reads are on disk. They are for the external sets; for Bio-GO-SHIP the `ko_by_taxon` stash is only
local.

| Set | runs | profiled | started, not done | markers (median, 10-90%) | B+A read % | genus or deeper | Spearman vs KO | Bray-Curtis | SingleM / KO share in matched genera | s per Gbp |
|---|---:|---:|---:|---|---|---|---|---|---|---:|
| biogoship_public | 935 | 81 | 39 | 59 (56-59) | 42.4 (31.5-61.5) | 0.82 (0.77-0.88) | (local) | (local) | (local) | 657 |
| tara_pacific | 84 | 77 | 5 | 59 (59-59) | 69.8 (62.1-77.9) | 0.95 (0.92-0.96) | 0.84 (0.79-0.87), n 76 | 0.13 | 0.87 / 0.86 | 54 |
| emo_bon | 131 | 118 | 12 | 59 (58-59) | 59.3 (12.9-73.3) | 0.81 (0.45-0.94) | 0.83 (0.68-0.91), n 118 | 0.20 | 0.89 / 0.88 | 92 |
| jgi_flinkstrom | 90 | 82 | 8 | 59 (59-59) | 67.8 (55.5-83.4) | 0.94 (0.90-0.96) | 0.85 (0.81-0.89), n 81 | 0.20 | 0.91 / 0.77 | 235 |

No SingleM warnings in any set. Genus agreement with the KO pipeline is the same in all three external sets as in
the Bio-GO-SHIP pilot (Spearman 0.82). So SingleM is consistent across sets, which is what a common currency needs.

**Flags:**
- **Tara Pacific ERR11733811** (I28, 2018-03-19; kept in the R93 external set, 0.2-3 µm). Bacteria + Archaea are 0.52%
  of reads, and genus-or-deeper is < 50%. The KO pipeline agrees: its domain KO reads are Eukaryota 301,649, Bacteria
  15,964, Archaea 153, and the top phylum is Metazoa (220,246). It is an animal-dominated library, not a SingleM fault,
  and it is a candidate to exclude from the external evaluation.
- **EMO BON: 24 flags, all in the 3 µm fraction** (EMT21, IUIEilat, NRMCB, ROSKOGO, VB). These are low coverage and
  little placed at genus. That is expected for the large-particle fraction (few prokaryote reads, many novel
  particle-attached lineages). The lowest Spearman values are in the same stations: IUIEilat 0.44-0.60, NRMCB 0.54.
- **JGI: the KO side has 0.77 of its reads in matched genera.** So 23% of KO genus reads are in genera SingleM does not
  report. Marineland has the lowest agreement: Spearman 0.62-0.64 (n 2).
- **Bio-GO-SHIP: one run flagged, P182016_050** (markers < 80% of the median).
- **Bio-GO-SHIP time per Gbp** is 657 (427-1,475) s, against 308 in the pilot. At that rate the full 935 runs would take
  ≈ 650 task-hours.

**Started but not done:** biogoship_public 39, tara_pacific 5, emo_bon 12, jgi_flinkstrom 8. For Bio-GO-SHIP these
include runs still in progress. The external sets have finished, so theirs are failures. Their reads were not deleted
(deletion only follows a done). The check now reads each `pipe.log`: it calls a run "running?" if the log was written
in the last 2 h with no error, and otherwise groups the failures by their error line. Earlier versions printed the run
count in place of rho when no agreement existed; that is fixed.

**Check run 2 (user, 2026-12-08; Bio-GO-SHIP tar back, 208 rows profiled).**

*The 39 Bio-GO-SHIP runs that had started but not finished.* None remains: they were in progress.

*External failures, all 25 the same.* Tara Pacific 5, EMO BON 12 and JGI 8 failed with
`extern.ExternCalledProcessError` from `diamond blastx`. They are not the largest runs: the failed Tara runs are
36-48 Gbp (the set goes up to 95.6 Gbp), EMO BON 21.7-24.1 Gbp, and JGI 7.5-13.7 Gbp. The cause was cut off by the 160-character
line limit. The check now prints the program, its exit status and its stderr (tested on a mock "No space left on
device" log).

*Bug found: 24 C13.5 "v2" libraries had their v1 partner's run.* `build_bgs_public_set.py` looked up the run through
the library's FAIRe sample and kept the sample's first run. C13.5 v1 and v2 share a FAIRe sample, so each of the 24 v2
libraries got the v1 run (e.g. C132020_073v2 → SRR13122055 instead of SRR13122054). 935 rows therefore held only 911
distinct runs.

Fix: a library now takes the run whose ENA library_name is that library; the sample's first run is only the fallback.
In the rebuilt `runs.csv`, 24 rows changed, all 935 runs are distinct, and no MiSeq amplicon run is picked (NovaSeq
897, HiSeq 4000 38; 1.59 TB). The 24 v2 runs (38.6 GB, 84.1 Gbp) still need downloading and profiling. Nothing else
used this list: the KO pipeline worked from the Bio-GO-SHIP library files, not from SRA.

Other ENA runs that share a library's sample_title are MiSeq nifH or 16S amplicons; all 935 rows avoid them.

*Agreement for Bio-GO-SHIP.* The `ko_by_taxon` stash names the I07N, I09N and P18 libraries by run accession, so the
check now looks up the stash by sample_id first. 203 distinct runs are profiled, all with KO genus reads:

| Measure | median (10-90%) |
|---|---|
| SingleM / KO share in matched genera | 0.87 (0.84-0.91) / 0.87 (0.82-0.90) |
| genera matched | 53 (31-68) |
| Spearman of log shares | 0.79 (0.71-0.86) |
| Bray-Curtis (matched genera) | 0.17 (0.12-0.25) |
| by section, median Spearman | P18 0.90 (n 10), AE1319 0.87 (1), AMT28 0.84 (3), I09N 0.80 (68), I07N 0.78 (49), C13.5 0.77 (72) |
| lowest | I7N2018_037GS 0.53, C132020_220 0.59, I7N2018_001GS 0.60, C132020_234 0.64, C132020_198 0.65 |

Fewer genera match than in the pilot (53 against 86) because the runs profiled so far are the smallest (the list is
sorted smallest first). Their median is 1.71 Gbp against 6.95 Gbp in the pilot, and prokaryote coverage is 365 against
867. Genera matched follow coverage (Spearman 0.85), but agreement does not: across the 203 runs, Spearman with Gbp is
0.15, with prokaryote coverage 0.05, and with genera matched −0.06. The small-first order is probably also why time per
Gbp is higher than in the pilot (646 against 308 s): fixed costs weigh more on small runs.
Agreement is a little lower than in the external sets (0.83-0.85) but of the same kind. The question that matters is
still predictability (R119 test).

**Check run 3 (user, 2026-12-08).** No jobs are running, so every started-but-not-done run has failed. The header's
"probably still running" clause now appears only when such runs exist. All 25 failures read `diamond blastx` exit
status 1, with "STDERR was: None": SingleM did not capture diamond's stderr. The check now prints the non-INFO lines just
before the traceback, which is where diamond's own error lands in `pipe.log` (tested on a mock log).

**16S amplicon job back (job 96416, finished 2026-12-08 13:26; tail of the .out only):**
- Mapped reads per run: prokaryote median 14,274 (10-90% 8,962-22,088); organelle 363 (74-1,003); eukaryote 0 (0-4).
- Shares of mapped reads: prokaryote 0.970, organelle 0.029, eukaryote 0.000.
- Prokaryote reads at a GTDB genus (confidence ≥ 0.8): median 0.604.
- 459 genera; 2 runs with < 5,000 prokaryote reads.
- Top genera by mean share: Prochlorococcus_A 0.277, Pelagilacustribacter 0.046, Pelagibacter 0.036, Vibrio 0.027,
  Actinomarina 0.011, TMED54 0.011, CACNXK01 0.010, Eutrophosalina 0.009, REDSEA-S09-B13 0.009, MED-G13 0.007,
  Luminiphilus 0.007, CACPNW01 0.006.
- One run's cutadapt: 62,819 pairs, 36,524 written (58.1%).

To check once the full .out is in:
- **Primer pair.** Eukaryote reads near 0 fit 515F-Y/926R, whose 18S product is too long to merge from 2×300.
- **Pairs lost at cutadapt (42% in the run shown).** Possibly amplicons ligated in both orientations, which a
  one-orientation trim drops.
- **Vibrio's mean share of 0.027.** Is it a few samples?

## R124. Harmonization test bed, first look: 16S amplicon genera vs SingleM genera on the same Bio-GO-SHIP water (2026-12-08; coverage project)

**16S job, full .out (job 96416, 2026-12-08).**

*Software and inputs.* cutadapt 5.2; vsearch 2.32.0; GTDB SSU `ssu_all_r232` (the same release as SingleM). Reads for
462 of 465 runs were verified (3 missing).

*Primers detected* (median share of reads starting with the primer):
- R1: 515F-Y 0.969, 515F 0.968, the 16-nt short 515F-Y 0.973.
- R2: 926R 0.926 (907R 0.273, a near-identical sequence).

So the pair is **515F-Y/926R** (Parada). The job picked the short 515F-Y, which leaves 3 primer bases (TAA) on every
read: harmless for ASVs and taxonomy. The primer choice now takes the longest primer within 0.01 of the best share.

*Reads per run* (median, 10-90%):

| Step | Reads |
|---|---|
| read pairs | 54,911 (35,650-73,905) |
| with primers | 41,452 (25,775-67,796) |
| merged | 27,514 (17,821-40,753) |
| filtered | 17,696 (11,775-25,832) |
| mapped to ASVs | 14,598 (9,037-22,978) |

- 7,286 ASVs; 84.0% of filtered reads matched an ASV.
- Merging loses about a third of the primer-trimmed pairs. That is probably mostly 18S: with 515F-Y/926R the 18S product
  is too long for 2×300 reads to overlap. This fits eukaryote ≈ 0 in the merged reads.

**GTDB SINTAX misplaces lineages without a GTDB 16S.** "Vibrio" in every sample came from ASV_5 (2.1% of all reads).
SILVA calls ASV_5 *Candidatus* Actinomarina (1.00); GTDB calls it Vibrio, phylum to species all at 0.80. Actinomarina
and many other marine GTDB genera are MAG-only, with no 16S in the GTDB SSU file, so SINTAX lands on an unrelated genus.

Fix in `amplicon_16s.py tables`: the GTDB genus is dropped when its phylum contradicts a confident SILVA phylum. Names
are compared with GTDB suffixes dropped and clear synonyms mapped (SAR406 = Fidelibacterota, SAR324, Dadabacteria =
Desulfobacterota_D, ...).
- Affected: 1,358 ASVs, 0.124 of mapped reads; 0.044 of reads had a GTDB genus at the cutoff.
- Largest conflicts, as share of reads (GTDB phylum / SILVA phylum): Bacteroidota / Pseudomonadota 0.037; Pseudomonadota /
  Actinomycetota 0.024; Verrucomicrobiota / Pseudomonadota 0.006.
- Rerun locally on the returned tables: prokaryote reads at a GTDB genus 0.573 (was 0.604); 401 genera (was 459).
- Vibrio falls to a mean of 0.015 of genus-assigned 16S reads. The remaining Vibrio ASVs are Vibrio in SILVA too (1.00),
  so they are real. SingleM finds Vibrio in 30% of samples at a mean of 0.0026; Vibrio carries about 9-14 rRNA copies.

**Comparison** (`scripts/amplicon_vs_singlem.py` → `data/results/amplicon_vs_singlem/{pairs.csv, genera.csv,
summary.txt}`). 100 pairs so far (I09N-2016 55, I07N-2018 45): every 16S sample whose metagenome SingleM has profiled
(the smallest runs first); all 100 also have KO genus reads.

| Per sample, median (10-90%) | 16S vs SingleM | 16S vs KO | SingleM vs KO |
|---|---|---|---|
| first side's share in matched genera | 0.92 (0.85-0.96) | 0.84 (0.78-0.89) | 0.87 (0.84-0.90) |
| second side's share in matched genera | 0.94 (0.90-0.96) | 0.82 (0.77-0.88) | 0.87 (0.84-0.89) |
| genera matched | 52 (32-65) | 107 (85-143) | 52.5 (31-68) |
| Spearman of log shares | 0.70 (0.58-0.82) | 0.69 (0.63-0.75) | 0.80 (0.72-0.85) |
| Bray-Curtis (matched genera) | 0.30 (0.22-0.37) | 0.44 (0.34-0.54) | 0.17 (0.12-0.25) |

- 16S prokaryote reads without a GTDB genus: 0.44 (0.37-0.52).
- Per genus (46 genera on both sides in ≥ 50% of pairs):
  - Spearman across samples of 16S vs SingleM shares: median 0.55 (10-90% 0.20-0.78);
  - mean-share ratio 16S / SingleM: median 0.93 (0.39-1.83).

| Genus | 16S mean | SingleM mean | ratio | Spearman across samples |
|---|---:|---:|---:|---:|
| Prochlorococcus | 0.492 | 0.321 | 1.54 | 0.10 |
| Pelagibacter | 0.066 | 0.207 | 0.32 | 0.52 |
| Actinomarina | 0.021 | 0.067 | 0.32 | 0.42 |
| Pelagilacustribacter | 0.080 | 0.063 | 1.26 | 0.80 |
| CACNXK01 | 0.018 | 0.023 | 0.82 | 0.64 |
| SAR86A | 0.000 | 0.018 | 0.03 | 0.49 |
| TMED112 | 0.008 | 0.015 | 0.54 | 0.69 |
| CACNXQ01 | 0.006 | 0.011 | 0.56 | 0.78 |

**Prochlorococcus: a cruise offset, reversed between methods.** Mean share by cruise:

| Cruise | 16S | SingleM | Spearman, 16S vs SingleM |
|---|---:|---:|---:|
| I07N-2018 | 0.444 | 0.355 | 0.51 |
| I09N-2016 | 0.532 | 0.293 | 0.41 |

SingleM puts more Prochlorococcus on I07N, and 16S puts more on I09N. That opposite between-cruise shift is what pulls
the pooled correlation down to 0.10. It is a batch-like difference on one side, most likely in the amplicon runs (two
MiSeq batches, one per cruise). SAR11, summing Pelagibacter and Pelagilacustribacter, also co-varies weakly between the
two methods: pooled 0.29, I07N 0.37, I09N 0.21.

**Reading.**
1. The 16S genus view is further from both metagenome views than they are from each other: Spearman 0.70 against 0.80,
   Bray-Curtis 0.30 against 0.17.
2. 44% of 16S prokaryote reads get no GTDB genus. GTDB names are built on genomes, and many abundant marine genera are
   MAGs without 16S (SAR86A is absent from 16S, though 0.018 in SingleM). Copy number and primer bias then scale what
   does match: Prochlorococcus 1.5× and Pelagibacter 0.3× relative to SingleM.
3. Within a cruise, the main genera co-vary moderately (0.4-0.5). Across cruises a batch shift appears.
4. Harmonization options:
   - (a) per-genus scaling, which cannot fix the 44% unassigned or the per-cruise shifts;
   - (b) an empirical map from ASVs to SingleM genera, learned on the paired samples (443 once SingleM is done), with
     cruise held out;
   - (c) skip names: predict Granite-relevant community states from 16S directly, and compare their skill with SingleM's.
   The test that decides is the Granite skill of 16S-derived vs SingleM-derived profiles on I07N and I09N, each cruise
   held out. It waits for the rest of SingleM on those two cruises.

**Follow-up (user questions, 2026-12-08): is SingleM vs KO at Spearman 0.8 rough, can the 44% be fixed, and how would a
16S → SingleM map reach unpaired samples?**

*SingleM vs KO, by abundance* (203 Bio-GO-SHIP runs). Median within-sample Spearman, keeping genera above a share on
both sides:

| Genera kept | Spearman | Genera per sample (typical) |
|---|---:|---:|
| all | 0.79 | 58 |
| > 0.1% | 0.86 | 46 |
| > 0.5% | 0.85 | 17 |
| > 1% | 0.88 | 8 |

So the low tail comes from rare genera, which are counting noise on both sides.

What a model uses is each genus across samples. For the 16 genera in ≥ 90% of runs, the median Spearman of log shares
across samples is 0.85 pooled and 0.80 within a cruise:
- Prochlorococcus 0.89 (0.85 within a cruise);
- Pelagibacter 0.70 (0.76);
- Actinomarina 0.93 (0.88);
- SAR86A 0.89 (0.89);
- CACNXK01 0.92 (0.76);
- HIMB59 0.86 (0.76);
- TMED112 0.92 (0.86);
- CACNXQ01 0.28 (0.45).

*Where the 16S reads without a GTDB genus go* (share of all prokaryote 16S reads, by SILVA label):
- SAR11 (Pelagibacterales): Clade Ia 0.105, Clade I with no subclade 0.091, Clade Ib 0.052, Clade II 0.017.
- Candidatus Actinomarina 0.035.
- Prochlorococcus MIT9313 0.015.
- AEGEAN-169 0.014.
- Synechococcus CC9902 0.011.
- Marine Group II 0.010.
- no SILVA label 0.012.

Most of the gap is genera that GTDB splits by whole-genome distance (SAR11 into Pelagibacter, Pelagilacustribacter,
...; Prochlorococcus into _A, _B, ...), which a ~370 bp V4-V5 fragment cannot tell apart. Lineages with no 16S in GTDB
(Actinomarina) add to it.

Share of prokaryote reads with a name, median per run:
- GTDB ≥ 0.8 with the phylum check (current): 0.573;
- GTDB ≥ 0.5 with the phylum check: 0.735;
- SILVA ≥ 0.8: 0.456;
- SILVA ≥ 0.5: 0.611;
- SILVA family ≥ 0.8: 0.888.

So a different database or cutoff does not close the gap. The fix is to compare at the rank 16S can resolve. Each ASV
is assigned to its deepest confident GTDB node (genus, else family, ...), and SingleM, whose profile is hierarchical
too, is summed onto the same nodes (e.g. SAR11 as GTDB family Pelagibacteraceae; all Prochlorococcus together).
Planned as the next version of the comparison.

*Unpaired samples.*
- **What the map learns.** It maps a 16S composition to SingleM's units. Per-taxon multiplicative biases (16S copy
  number, primer match, extraction) are constants that become fixed offsets in log space, so they are learned once
  from the paired samples and apply to any sample with the same primer pair.
- **What it cannot learn: shifts per study or batch.** One example is the Prochlorococcus offset between cruises
  (R124). Those need per-study handling: a study intercept, centring per study, or a few-shot calibration with a
  handful of metagenomes from that study.
- **Other primer pairs need their own paired data.**

Samples in the FAIRe candidates with both a metagenome and amplicon runs: 1,534 in 14 studies. Largest:
- Bio-GO-SHIP 899 (16S and nifH);
- PRJEB40903 338 (10 site-days);
- PRJNA1163745 106 (3);
- PRJEB54611 55 (41; in the new metagenome set);
- PRJEB22348 45 (18);
- PRJNA222777 18 (15; in the set).

Primer pairs are not checked yet; the amplicon job detects them.

*Diamond failures (user log, 2026-12-08).* The traceback shows the failing call: `diamond blastx` prefilter on the raw
`_1.fastq.gz`, with block size 0.5, `--target-indexed`, `-c1` and 16 threads. Diamond's own error line is above the
traceback, between "Masking reference" and "Traceback", and is still needed. Memory (OOM) is also to be checked with
`sacct`.

## R125. Rank-matched units for 16S ↔ SingleM (2026-12-08; coverage project)

**Request (user, 2026-12-08).** Build the rank-matched comparison. It is to be tested in the Granite step next to the
no-rank (genus) version, once all profiles are in. The external sites hold quite different communities, so the mapping
there will be of interest too.

**Script**: `scripts/rank_matched.py [--tau 0.8] [--no-sm-cut]` →
`data/results/rank_matched/{units.csv, unit_shares_16s.csv.gz, unit_shares_singlem.csv.gz, pairs.csv,
units_compared.csv, summary.txt}`. `unit_shares_singlem` covers every profiled Bio-GO-SHIP run, paired or not, for the
Granite test.

**Steps:**
1. **Consistency with SILVA.**
   - The GTDB SINTAX path of an ASV is cut above any rank where it contradicts a confident SILVA call: phylum (R124), or
     class or order where SILVA's name is also a GTDB name.
   - Affected: 1,139 ASVs, 0.159 of prokaryote 16S reads.
   - Example: 0.9% of reads that SILVA calls SAR11 were placed by GTDB in Gammaproteobacteria (REDSEA-S09-B13).
2. **SILVA → GTDB crosswalk.** Learned from the ASVs both place confidently.
   - For each SILVA prefix (phylum to genus): the deepest GTDB node holding ≥ 90% of the reads of the ASVs GTDB places
     at least that deep, from ≥ 1,000 reads and ≥ 3 ASVs.
   - An ASV whose GTDB path is shallower, conflicting, or domain-only takes the target, if the target extends its own
     path.
   - Result: 167 SILVA prefixes; 1,796 ASVs moved, 0.400 of prokaryote 16S reads.
   - Examples: Pelagibacterales → f__Pelagibacteraceae; Cyanobiaceae and Prochlorococcus MIT9313 →
     g__Prochlorococcus_A.
   - Why it is needed: GTDB SINTAX is weak where GTDB has few 16S. ASV_3, a SAR11 ASV with 6.1% of all reads, gets
     only 0.57 at phylum, so 25.7% of 16S reads had stopped at domain.
   - Caveat: the targets come from the subset GTDB can classify.
3. **Tree cut, both sides, τ 0.8.**
   - Top-down, a node is split into children when ≥ τ of the 16S reads under it are resolved below it, and ≥ τ of the
     pooled SingleM coverage under it lies in children that hold ≥ 0.1% of its 16S reads.
   - Otherwise the node is a unit. Both sides are summed onto the units; reads above a unit are left out.
   - Units come from the 16S data they are used with: another 16S set gets its own crosswalk and cut.

**Results** (Bio-GO-SHIP: 462 16S runs; 203 SingleM runs; 100 pairs):

| | genus (R124) | units, 16S-only cut | units, both-sided cut (default) |
|---|---|---|---|
| units | — | 282 (genus 222, family 41, order 14, class 5) | 111 (genus 48, family 24, order 19, class 9, phylum 11) |
| 16S prokaryote reads placed | 0.56 with a genus | 0.87 (0.85-0.89) | 0.89 (0.86-0.90) |
| SingleM coverage placed | — | 0.73 (0.65-0.77); no unit 0.16, above a unit 0.11 | 0.87 (0.83-0.90); no unit 0.06, above a unit 0.07 |
| units / genera on both sides, per pair | 52 (32-65) | — | 33 (22-42) |
| per-pair Spearman of log shares | 0.70 (0.58-0.82) | 0.79 (0.67-0.84) | **0.83 (0.75-0.91)** |
| per-pair Bray-Curtis | 0.30 (0.22-0.37) | 0.17 (0.11-0.22) | 0.18 (0.11-0.26) |
| per unit, Spearman across samples, pooled | 0.55 (0.20-0.78) | 0.56 (0.16-0.79) | 0.63 (0.20-0.79) |
| per unit, within cruise | — | 0.60 (0.36-0.81) | 0.62 (0.29-0.79) |
| per unit, 16S / SingleM share ratio | 0.93 | 0.66 | 0.72 (0.33-1.25) |

Default units, mean share (16S / SingleM), with Spearman across samples (pooled, within cruise):

| Unit | 16S / SingleM | Spearman pooled | Spearman within cruise |
|---|---|---:|---:|
| g__Prochlorococcus_A | 0.341 / 0.309 | 0.40 | 0.57 |
| g__Pelagibacter | 0.303 / 0.201 | 0.71 | 0.67 |
| c__Gammaproteobacteria | 0.071 / 0.146 | −0.08 | 0.41 |
| g__Actinomarina | 0.051 / 0.065 | 0.90 | 0.89 |
| g__Pelagilacustribacter | 0.065 / 0.061 | 0.73 | 0.76 |
| f__Flavobacteriaceae | 0.043 / 0.037 | 0.29 | 0.66 |
| f__Rhodobacteraceae | 0.015 / 0.022 | 0.23 | 0.56 |
| o__Marinisomatales | 0.015 / 0.020 | 0.79 | 0.54 |
| f__Poseidoniaceae | 0.013 / 0.019 | 0.69 | 0.67 |
| f__Puniceispirillaceae | 0.005 / 0.015 | 0.35 | 0.62 |
| g__CACNXQ01 | 0.004 / 0.010 | 0.77 | 0.85 |
| p__Planctomycetota | 0.006 / 0.008 | 0.66 | 0.71 |

**Reading.**
- Matching ranks lifts per-sample agreement between 16S and SingleM from 0.70 to 0.83, the level of SingleM vs KO
  (0.79 all genera; 0.86 above 0.1%). Both sides keep about 0.9 of their reads.
- Gammaproteobacteria stays one class unit, because 16S does not reach SAR86A and its relatives.
- Several units co-vary within a cruise but not pooled (Gammaproteobacteria, Flavobacteriaceae, Rhodobacteraceae,
  Prochlorococcus). That is the cruise (batch) shift of R124, which a per-study offset should absorb.

For the Granite test: genus (no-rank) and rank-matched profiles, from 16S and from SingleM, on I07N and I09N with each
cruise held out, once SingleM has finished those cruises.

**Decisions written up** in HARMONIZATION.md (user request, 2026-12-09). It lists every choice in the amplicon
processing, the ASV placement, the unit cut, the metrics and the Granite test, each with its reason, alternatives and
the parameter that changes it, plus the open questions.

**Diamond, retry (user, 2026-12-09).** The 25 failed runs were resubmitted with `--mem=96G` (job 96474), and they
failed again with the same error. Example: emo_bon ERR14888978 on the `_2` file, after its `_1` file passed. So memory
is not the cause. SingleM still records "STDERR was: None". `cluster/diamond_debug.sbatch` (CLUSTER.md X14) reruns
diamond as SingleM calls it, with stderr kept, and checks the read file.

**Diamond, cause found (job 96519, 2026-12-09): the read files are malformed, not SingleM.** The diamond debug job ran
on emo_bon ERR14888978 `_2.fastq.gz`, a 20 M-pair subsample written 2026-11-23:
- **The file:** gzip OK and 80,000,000 lines, but it is not valid FASTQ. Read lengths run from 0 to 10,661,350;
  2,942,884 sequence lines hold characters other than ACGTN; 1,397,582 records have sequence and quality of different
  lengths; 2,943,396 headers are bad.
- **Diamond:** "Loading query sequences... Error: Invalid character in sequence: 'F'". A quality line was read as a
  sequence once the records went out of frame. Diamond reads the query in blocks, so it fails at the first bad block
  (block 6 here). That is why `_1` could pass and `_2` fail.

The subsample check in `download_reads.sbatch` (`cut_stream`) counted lines only, so the file passed as complete.

**The 25 SingleM failures are exactly the 25 runs whose KO-pipeline input fell short.** The KO pipeline's pairs_in is
below the expected min(read pairs, 20 M) for exactly these runs and no others: Tara Pacific 5 of 82, EMO BON 12 of 130,
JGI 8 of 89. Its input stopped at the first bad record (counts in round thousands), so for these runs the KO profiles of
R90-R120 rest on only the clean start of the file:

| Set | run: pairs read by the KO pipeline / expected |
|---|---|
| Tara Pacific | ERR11733796 0.493, ERR11733709 0.498, ERR11733637 0.399, ERR11733853 0.547, ERR12071049 0.378 |
| EMO BON | ERR14888978 0.853, ERR14888977 0.660, ERR13954739 0.735, ERR14888798 0.806, ERR14888975 0.069, ERR14888972 0.882, ERR14888973 0.745, ERR14888899 0.480, ERR13955092 0.137, ERR14888679 0.975, ERR13954276 0.005 (103,000 pairs), ERR14888793 0.360 |
| JGI | SRR8361104 0.600, SRR8361102 0.078, SRR7054528 0.038 (765,000 pairs), SRR8361517 0.530, SRR8361371 0.706, SRR8360548 0.230, SRR8360547 0.825, SRR7608232 0.552 |

The start of a file is a random subset of its reads, so composition should be unbiased, only noisier. That matters
mainly for the runs with few pairs left (ERR13954276, SRR7054528, ERR14888975, SRR8361102, ERR13955092). They are 25 of
the 301 external runs used in the R93-R120 evaluations. Not re-run: the KO pipeline is being replaced, and the SingleM
profiles of these runs will be complete once the files are fetched again.

**Fixes:**
1. `download_reads.sbatch` `cut_stream` now checks every record: an `@` header, a `+` separator, and sequence and
   quality of equal length. Any bad record rejects the file, which is then fetched again. Tested on a good and a broken
   file.
2. `cluster/validate_fastq.sbatch` (CLUSTER.md X15) checks every subsampled file of the given sets (`ALL=1` for all
   files). With `FIX=1` it sets bad files aside as `.bad` and clears their markers, so the next download fetches them.
   Full-size files passed ENA's MD5 and need no check.

The cause of the corruption is not known. All 25 files are subsamples, and the subsample can come from an earlier
partial `.part` file or from a cut stream.

**Why both SILVA and GTDB (user question, 2026-12-09).** Both are used only for the 16S amplicons. SingleM uses GTDB
alone, inside its metapackage. GTDB SSU gives the 16S the same names as SingleM, which matching requires. SILVA covers
what GTDB's 16S file lacks:
- chloroplast, mitochondria and eukaryote sequences, for the filter;
- many marine lineages known only from MAGs, without 16S, which GTDB then misplaces (R124, R125);
- SAR11, where SINTAX on GTDB is unsure even at phylum.

SILVA alone would not do: its names do not match SingleM (SAR11 Clade Ia against GTDB genera), so a crosswalk would be
needed anyway. Recorded in HARMONIZATION.md.

**Note for the paper agent** (user request, 2026-12-09): `NOTE_external_reads_malformed.md`, with a pointer at the top
of README.md. It lists the affected runs and samples and what enters the paper:
- Tara Pacific: 4 of 81 target samples;
- EMO BON: 10 of 122;
- JGI: 8 of 88;
- 6 of the 80 runs in the R99 harmonization test.

It also sets out how to update: re-map and re-count from the X15 downloads, rebuild the external targets and the joint
NMF cache, rerun R93-R105 and Figure 4, and report both versions.

**X15 progress (2026-12-10).**
- The first validation run (`logs/fastq_check_20261209_094804.tsv`) covered Tara Pacific only: 7 malformed files, 158 ok.
  Those were re-downloaded with the record check (job 96569), and Tara Pacific is now 84 of 84 runs profiled.
- EMO BON and JGI were not validated, so their malformed files kept their `.ok`/`.sub` markers (dated 2026-11-23 and
  11-26) and the download skipped them. SingleM then failed again on the same files: EMO BON 118 of 131 profiled
  (12 failed, 1 run not downloaded); JGI 82 of 90 (6 failed, 2 started on the old files). Validation with FIX=1 on these
  two sets is running; then re-download and re-profile.
- JGI, 82 profiled runs, against the current KO genus reads (81 with both): Spearman 0.85 (0.81-0.89); Bray-Curtis 0.20
  (0.15-0.27); SingleM share in matched genera 0.91; KO share 0.77; Bacteria + Archaea reads 67.8%; placed at genus or
  deeper 0.94.
- The download log shows the check rejecting streams: transfers cut mid-record (counted as 1 bad record), and one
  stream with 8,596,168 bad records, probably how the November files went bad.
- Added (764af68): sequence lines with characters other than ACGTN now also count as bad records, in the download and
  in `validate_fastq.sbatch`. diamond rejects these ("Invalid character in sequence").
- EMO BON validation with FIX=1 (job 96670, `logs/fastq_check_20261210_093019.tsv`): 13 malformed files, 248 ok. The
  13 files are the 12 failed runs (ERR13955092 has both files bad). Each holds exactly 20,000,000 records, so the old
  line count passed them. The bad-line counts run from 1,371,157 (ERR14888679_1) to 56,018,966 (ERR13954276_2); a line
  can count more than once. The files are set aside as `.bad`. JGI was not in this run's SETS, so it still needs one.

## R126. Map of the FAIRe samples planned for the coverage project, larger case (2026-12-14; coverage project)

**What is counted.** Every FAIRe candidate sample from R122 (coordinates, a full date in 2016 or later, surface or depth
not given, sea water), both documentation buckets, no minimum study size. Samples of sets already used are left out
(Bio-GO-SHIP, Tara Pacific, EMO BON, JGI: 1,836). The assay comes from the sample's ENA runs, so a sample with both
kinds counts under each. Figure: `figures/output/faire_candidates_map.{png,pdf}` (`figures/faire_candidates_map.py`);
counts in `figures/output/faire_candidates_map_counts.txt`.

**Marker per study** (`scripts/faire_marker_classes.py` → `data/external/faire_candidates/study_markers.csv`).
`studies.csv` cuts target_gene at 40 characters and has none for 175 metabarcoding studies. So the marker is read from
all FAIRe assay text of the study (target_gene, subfragment, assay names, primer names, run-level assay names), by
regex for 16S / prokaryote primers and 18S / eukaryote primers. Studies with neither also get their ENA study title and
description (`ena_study_text.csv`, 188 projects fetched from the ENA portal API).

Metabarcoding samples (34,900, not already used) by marker:

| Marker | FAIRe text only | + ENA text |
|---|---:|---:|
| 16S | 12,965 | 15,944 |
| 16S + 18S | 6,796 | 8,205 |
| 18S | 2,378 | 4,004 |
| other (12S, COI, ITS, ...) | 2,603 | 3,662 |
| unknown | 10,158 | 3,085 |

**On the map:**

| | Samples | Studies | Site-days | Map points (0.01° sites) |
|---|---:|---:|---:|---:|
| Metagenomes | 4,410 | 231 | 982 | 545 |
| 16S amplicons (incl. studies with both) | 24,149 | 274 | 5,338 | 1,106 (16S only) |
| 18S amplicons (incl. studies with both) | 12,209 | 129 | 3,667 | 590 (18S only) |
| studies with both 16S and 18S | 8,205 | | | 1,163 |

Left off the map: 3,662 amplicon samples with other markers, 3,085 with no marker recorded anywhere. The metagenome
count is all candidate metagenome samples. The first download set (R122: Illumina paired, ≥ 1 M pairs, studies with
≥ 20 site-days) is 331 of them.

Caveats:
- The marker is per study, so a study that ran both 16S and 18S counts all of its samples under both.
- The ENA-text step matches words such as "bacteria" or "eukaryote" in descriptions, so a few studies may be called
  16S / 18S from their topic rather than their primers.

**Addendum: where the full database goes** (user question 2026-12-14: FAIRe holds ~97,000 16S and ~84,000 metagenome
samples; why so few here?). The 2026-12-04 strict export is the newest snapshot. The R122 sample filters, run on all of
it, by the study's FAIRe assay (study × sample rows; "16S" = metabarcoding studies whose assay text names 16S; mixed
studies counted with metagenomes):

| Step | 16S studies | other metabarcoding | metagenome + mixed | other / unknown |
|---|---:|---:|---:|---:|
| all rows | 161,755 | 33,519 | 111,027 | 187,743 |
| sample, not control | 160,039 | 33,290 | 110,905 | 186,430 |
| coordinates | 129,125 | 28,116 | 80,963 | 106,873 |
| full date (day) | 99,520 | 20,140 | 59,531 | 80,465 |
| 2016 or later | 66,151 | 15,218 | 31,088 | 44,453 |
| surface (≤ 10 m) or depth not given | 53,433 | 10,922 | 22,218 | 32,732 |
| water medium | 39,035 | 7,654 | 18,004 | 23,816 |
| at sea | 35,183 | 5,958 | 14,547 | 21,231 |
| runs in SRA / ENA / DDBJ | 31,071 | 5,861 | 5,886 | 19,263 |

Year of samples with coordinates (any date form): 16S studies ≥ 2016 83,419, 2010-15 37,969, ≤ 2009 4,843, no year
2,894; metagenome + mixed ≥ 2016 46,980, 2010-15 21,044, ≤ 2009 11,917, no year 1,022. Deeper than 10 m among the
dated ≥ 2016 rows: 16S 12,718; metagenome + mixed 8,870.

The largest losses for metagenomes are the date (pre-2016 or no full date) and the run step: 8,661 rows that pass every
other filter have no SRA / ENA / DDBJ run (JGI IMG, GSA and similar). After that, ENA's library strategy puts 4,410 new
samples (plus 912 already used) as true WGS. For 16S the losses are spread over coordinates, date, depth and medium.

**Map redone on the "at sea" set** (user, 2026-12-14: use the 35,183 / 14,547 numbers for now, refine later).
`scripts/faire_at_sea.py` → `data/external/faire_candidates/at_sea_samples.csv.gz` (76,919 study × sample rows): the
R122 filters up to "at sea". Reads in SRA / ENA / DDBJ are not required. There is no reanalysis removal, and samples
already used (Bio-GO-SHIP, Tara, EMO BON, JGI) are kept. Assay is the study's FAIRe label (mixed with metagenomes); the
marker comes from `study_markers.csv`.

| On the map | Samples | Studies | Site-days | Map points |
|---|---:|---:|---:|---:|
| Metagenome + mixed studies | 14,547 | 37 | 1,750 | 1,353 |
| 16S amplicons (incl. both) | 35,183 | 233 | 4,982 | 1,463 (16S only) |
| 18S amplicons (incl. both) | 15,667 | 93 | 3,222 | 316 (18S only) |
| studies with both 16S and 18S | 12,981 | 62 | 2,716 | 1,234 |

The metagenome study count is low (37, against 231 by ENA runs in the first version) because most small studies carry
no assay label in FAIRe; the ENA-run version counted them by their runs. The first version's counts are kept above.

R101 note (2026-12-15), methods check of the 1,215 main-model tiles (main_model.setup unit; fixed position;
"prefer-SST" rule, which after the OSTIA fill is the closest-in-time clear tile because every tile then has SST):
- Time gap: all cruises ≤ 2.99 days except I09N 2016 (`search_products.py --section-max-days I09N=10`): all 54 of its
  tiles are 3.35–9.50 days from sampling (median 6.3). Overall 54 of 1,215 tiles (4.4%) are more than 3 days away.
- Position: 520 tiles centred, 695 shifted to the nearest clear window; offset median 2.66 km, 90th percentile 14.5,
  maximum 19.5 km. Clear fraction 0.80–1.00 (median 0.81).
- SST source: 928 same-overpass SLSTR, 31 SLSTR from another daytime overpass, 256 all-OSTIA (cruise-median SLSTR −
  OSTIA offset; 9 tiles whose own offset was rejected used the cruise offset). No same-overpass tile had OSTIA-filled
  pixels.
- Tile dates 2016-04-27 to 2025-04-23; 1,416 samples (in-situ temperature required) → 1,215 tiles.
- PISCES nitrate / phosphate: all 2,014 values from cmems_mod_glo_bgc_my_0.25deg_P1D-m (GLOBAL_MULTIYEAR_BGC_001_029),
  bilinear (2 nearest-valid), model level nearest the sample depth (0.5–6.5 m).
- Methods draft with these details added to PAPER_FIGURES.md ("Methods (draft)").

R101 addendum part 6 (2026-12-15): Figure 1a, b as binned bars (figures/fig1_v7.py → fig1_v7 with the coverage
panel c, fig1_v7_noc without it; table data/results/main_model/fig1_v7_bins.csv).
- What it shows: each KO is binned by its best skill, the highest R²/ceiling among Granite via community states,
  temperature and raw satellite (bins of 0.1; values above 1 go in the top bin). Bars count KOs, split by which input
  scores highest (no margin). The "< 0" row is grey: there no input beats the mean, so the "winner" is only the least
  bad.
- Shares among KOs with skill above 0 (largest-remainder rounding):
  - core (3,414 of 3,933): Granite 79%, temperature 11%, raw satellite 10% (exact 78.65 / 11.19 / 10.16; KOs 2,685 /
    382 / 347);
  - patchy (4,539 of 5,583): 75 / 13 / 12% (74.64 / 12.89 / 12.47; KOs 3,388 / 585 / 566).
  - Including the < 0 row, the v6 numbers stand (75 / 12 / 13 and 71 / 14 / 15).

| Best skill | Core: Granite | Temp. | Sat. | Total | Patchy: Granite | Temp. | Sat. | Total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| < 0 | 273 | 67 | 179 | 519 | 556 | 201 | 287 | 1,044 |
| 0–10% | 496 | 67 | 81 | 644 | 465 | 175 | 131 | 771 |
| 10–20% | 652 | 67 | 99 | 818 | 466 | 133 | 88 | 687 |
| 20–30% | 599 | 52 | 56 | 707 | 499 | 70 | 79 | 648 |
| 30–40% | 382 | 33 | 39 | 454 | 523 | 72 | 91 | 686 |
| 40–50% | 275 | 33 | 36 | 344 | 573 | 64 | 81 | 718 |
| 50–60% | 203 | 45 | 15 | 263 | 660 | 46 | 76 | 782 |
| 60–70% | 59 | 36 | 10 | 105 | 183 | 20 | 19 | 222 |
| 70–80% | 8 | 42 | 3 | 53 | 13 | 2 | 0 | 15 |
| 80–90% | 3 | 5 | 3 | 11 | 1 | 1 | 0 | 2 |
| 90–100% | 8 | 2 | 5 | 15 | 5 | 2 | 1 | 8 |

- Granite leads every bin from 0 to 60% for both sets: core 77–85%, patchy 60–84%.
- Temperature leads only the core 70–80% bin (42 of 53 KOs, the cyanobacterial photosynthesis / clock block of R59), and
  60–70% is split (Granite 56%).

R101 addendum part 7 (2026-12-15): Figure 1 final layout, Supplementary Table S1, and gene-level numbers for the
results text
- **Figure 1 = fig1_v8** (figures/fig1_v7.py `build_final`): a, b binned bars (part 6); c carrier strips. The category
  × domain heatmap and the coverage curve are dropped; their numbers go in the text (heatmap: eukaryotic KOs 0.50–0.56
  of the ceiling within every category with ≥ 10 of them, prokaryotic mostly 0.12–0.21; coverage: Granite reaches a
  quarter of the ceiling for 38.2% of core KOs, raw satellite 27.0%, temperature 21.7%, time & place 12.0%).
- **Supplementary Table S1**: tables/table_S_gene_predictability.csv (scripts/gene_table.py), 9,516 rows (3,933 core,
  5,583 patchy; 212 KOs in both). Columns are listed in the PAPER_FIGURES.md legend.
- **Taxonomic breadth**: scripts/ko_breadth.py → data/results/ko_carrier/ko_breadth.csv. Per KO, genus-level KO reads
  are pooled over 2,018 libraries. The effective number of genera is the exponential of the Shannon entropy. Across
  9,529 KOs: median 8.5 genera (IQR 4.6–19.3); top-genus share median 0.37.
- Gene numbers, full printout in data/results/main_model/gene_text_numbers.txt:
  - **Highest Granite R², core.** 92 core KOs have R² ≥ 0.5, and 91.3% of them are carried mainly by Prochlorococcus
    (top-genus share 0.83–0.97). Top 10, R² (ceiling):
    - mntB 0.68 (0.95), hoxH 0.68 (0.97), ndhJ 0.67, mntC 0.66;
    - acyl-ACP reductase K14330 0.66;
    - kaiB 0.65, mviM 0.65, ecfT 0.65, menI (E3.1.2.28) 0.64;
    - ndhK, ndhD, cpeS, pipX, ndhA, ntcA, nrdJ 0.64.

    Temperature is close for these genes (0.63–0.74).
  - **Best non-Prochlorococcus prokaryotic genes:** Actinomarina ganQ 0.62, hyfH 0.59, cbiM 0.59, ganP 0.56, dapdh
    0.55; Pelagibacter aguB 0.51 and K07395 0.51; mtsT 0.49.
  - **Eukaryotic genes (all Micromonas-carried at the top):** SPOP 0.49 (skill 0.72), MDN1 0.49, SETD3, DRS2, XRN1
    0.47 (skill 0.83), DDX5 0.46, ERK 0.45, RAD54 0.45.
  - **Patchy, abundance where present:** PPP4R1 0.65 (Micromonas), USP36/42 0.60, PPP2R1 0.58 (Emiliania), THOC1,
    RTEL1, SENP1 (Fragilariopsis), DNAI2 0.57.
  - **Skill ≥ 0.5, core:** 420 KOs. Carriers: Micromonas 162, Prochlorococcus 141, Pelagibacter 29, Actinomarina 12,
    Pelagomonas 10, Bathycoccus 8.
  - **Median Granite skill by top genus (core, ≥ 25 KOs):**
    - Micromonas 0.52 (275 KOs), Pelagomonas 0.40, Prochlorococcus 0.28 (885), AG-339-G14 0.24, Actinomarina 0.20,
      MGIIa 0.20, SAR86A 0.19, Pelagibacter 0.17 (755), Parasynechococcus 0.14;
    - MED-G52 0.09, Luminiphilus 0.05, AAA536-G10 0.04, MB11C04 −0.00.
  - **High-ceiling core KOs that no input predicts:** 699 of the 3,550 core KOs with a ceiling ≥ 0.5 have best skill
    < 0.05; 656 of them are prokaryotic.
    - Carriers: Pelagibacter 140 (20%, against 19% of all core KOs), Prochlorococcus 91, AAA536-G10 55, MED-G52 38.
    - Motility and chemotaxis (72 core KOs matched by name): median skill 0.03, and 43 of them are in this group (fliC
      ceiling 0.90, fliM, flhF, cheW, mcp −0.31).
    - Formate and C1 metabolism: fdoG, fdoH, FDH (−0.15), fdhD, tmm, soxA. nirK −0.07.
  - **Marker genes (skill Granite / temperature / raw satellite):**
    - phosphorus: phnD 0.46 / 0.45 / 0.35; pstS 0.38 / 0.34 / 0.50; pstB 0.39 / 0.30 / 0.50; alkaline phosphatase
      phoA (K01077) −0.07 / −0.18 / 0.06;
    - nitrogen: narB 0.42 / 0.43 / 0.33; ureC 0.27 / 0.39 / 0.31; urtA 0.22; nirA 0.03;
    - stress, photosynthesis and other: dnaK 0.45 / 0.33 / 0.42; rbcL 0.21; groEL 0.16; psbA 0.02; cspA 0.08;
      HSP20 −0.06;
    - patchy, where present: nifH (Trichodesmium, 28% of tiles) −0.04; nosZ −0.16; pmoA-amoA (Nitrosopelagicus, 16%)
      −0.37; phnJ 0.02.
  - **Temperature-led core KOs with best skill ≥ 0.6:** 85, of which Prochlorococcus 58, Micromonas 13, Actinomarina 7.
    Examples: ATPeF1A, AFG1, osmC, WDR5, kaiB, HSPA1, ndhD, gap2.
  - **Breadth against Granite skill:**
    - Core: Spearman ρ(log effective genera, skill) −0.236 (p 7e-51); top-genus share +0.258. Quartiles from narrowest
      to widest (1.2–11.1, 11.2–21.5, 21.5–36.8, 36.8–143.6 genera): medians 0.337 / 0.158 / 0.165 / 0.169.
    - Within core domains: prokaryotic ρ −0.124 (quartile medians 0.222 / 0.127 / 0.170 / 0.159); mixed +0.013 (not
      significant); eukaryotic +0.151 (0.499 / 0.522 / 0.502 / 0.550).
    - The narrowest core quartile is mostly Prochlorococcus 334 and Micromonas 200, then Pelagibacter 110. Median skill
      within it: Micromonas 0.53, Prochlorococcus 0.37, Pelagomonas 0.37, Actinomarina 0.34, MGIIa 0.20,
      Parasynechococcus 0.16.
    - Carrier-genus fixed effects (genera with ≥ 10 KOs) cut the OLS slope per e-fold of breadth from −0.073 to −0.038.
      Within single carriers (26 genera with ≥ 25 KOs) the median ρ is +0.045, ranging from −0.455 (Actinomarina) and
      −0.317 (Prochlorococcus) to +0.45 (MED-G13).
    - Patchy: ρ −0.096. Quartile medians 0.210 / 0.361 / 0.304 / 0.073 (not monotonic). Within eukaryotic patchy KOs,
      wider is better: ρ +0.338, 0.293 → 0.480.
  - **Conclusion:** narrow genes are easier on average only because the narrow genes are mostly those of two
    predictable carriers (Prochlorococcus, Micromonas). Breadth per se is not a consistent predictor; the identity of the
    carrier is.

## R127. SingleM vs KO-pipeline targets through Granite (R119 step 2): script built, dry run on 203 profiles (2026-12-17; coverage project)

**Status.** The full public Bio-GO-SHIP set (935 libraries) is downloaded and profiled on Morrill (user, 2026-12-17). The
Mac still holds only the first 203 profiles, so this is a dry run of the script, not the test.

**Script** `scripts/singlem_granite_test.py` → `data/results/singlem_granite/`. Same samples, tiles and model for every
target set: Granite 32 PCs, ridge with the per-target "cv" penalty, technical part removed as in `main_model.setup`,
every cruise held out in turn. Targets (CLR, features in ≥ 90% of the samples used):
- `ko_current`: the paper's genus targets;
- `ko_prok`: KO-pipeline Bacteria + Archaea genera;
- `singlem`: SingleM genera;
- `matched_ko` / `matched_singlem`: the genera prevalent on both sides, CLR over that shared set (paired per-genus R²);
- states: Hellinger NMF k = 8 on each source's genus shares (genera in ≥ 50%), fractions predicted the same way.

**Dry run** (203 samples, 142 tiles; C13.5 72, I09N 68, I07N 49, P18 10, AMT28 3, AE1319 1). With three cruises
dominating, held-out skill is negative for every target set, the current one included (median genus R² −0.129). So
these numbers say nothing about the comparison yet.

| Target | Genera | Pooled explained | Median genus R² |
|---|---:|---:|---:|
| ko_current | 429 | −0.179 | −0.129 |
| ko_prok | 298 | −0.160 | −0.132 |
| singlem | 20 | −0.275 | −0.260 |
| matched_ko | 16 | −0.209 | −0.051 |
| matched_singlem | 16 | −0.252 | −0.158 |
| states_ko_prok (k = 8) | — | −0.113 | — |
| states_singlem (k = 8) | — | −0.048 | — |

**What the dry run does show: SingleM sees far fewer genera per sample.**

| | Genera per sample (median) | in ≥ 90% of samples | ≥ 50% | ≥ 25% | Share of reads in the ≥ 50% genera |
|---|---:|---:|---:|---:|---:|
| SingleM | 64 | 20 | 53 | 82 | 0.951 |
| KO pipeline (prokaryotes) | 722 | 298 | 574 | 875 | 0.999 |

SingleM places reads of about 59 single-copy marker genes, so a genus below roughly one marker read per sample drops to
zero. The KO pipeline maps all reads to a 605 GB reference and keeps the rare tail. The abundant community (95% of
SingleM coverage) is shared. But per-genus targets shrink from ~300 to ~20 genera at the 90% rule. This matters for the
R119 bar: "median genus R²" must be compared on the matched genera, not on each side's own set. Options if the long tail
is needed: targets at family or order rank, a lower prevalence rule, or SingleM's OTU table instead of the taxonomy.

**Full run (2026-12-17), all 935 public libraries.** Morrill `--check`: 935 of 935 profiled; Bacteria + Archaea reads
40.3% (27.2-53.8); 59 markers (58-59); placed at genus or deeper 0.89 (0.83-0.92). 8 runs flagged for coverage < 20%
of the median: SRR12479946, SRR13122181, SRR12479891, SRR12479875, SRR12480178, SRR12479993 (also markers < 80%),
SRR12480121, SRR12480120. They are kept in the test. 935 samples on 526 tiles; cruises C13.5 249, I09N 239, I07N 235,
P18 102, AMT28 62, NH1418 23, AE1319 13, BVAL46 12.

| Target | Features | Pooled explained | Median R² (IQR) |
|---|---:|---:|---|
| ko_current (paper genus targets) | 429 | 0.177 | 0.064 (−0.073 to 0.313) |
| ko_prok | 350 | 0.203 | 0.110 (−0.072 to 0.350) |
| singlem | 25 | 0.028 | −0.074 (−0.146 to 0.072) |
| matched_ko | 17 | 0.113 | 0.183 (−0.097 to 0.318) |
| matched_singlem | 17 | −0.025 | −0.140 (−0.170 to −0.056) |
| states_ko_prok (NMF k = 8, 727 genera) | 8 | 0.194 | per state 0.44 0.32 −0.00 −0.09 0.23 0.59 −0.35 −0.11 |
| states_singlem (NMF k = 8, 74 genera) | 8 | 0.131 | per state −0.20 0.50 0.29 −0.07 0.41 0.28 −0.12 0.32 |

On the 17 matched genera, the paired difference (SingleM − KO) has median −0.116 (IQR −0.417 to +0.111); SingleM is
higher for 8 of 17.

**Verdict against the proposed bar: SingleM fails.**
- Matched genera: median R² −0.140 against 0.183 (gap 0.32, bar 0.02).
- States: 0.131 against 0.194 (gap 0.063).

Median R² by held-out cruise (matched_ko / matched_singlem; states ko / singlem):

| Cruise | matched KO | matched SingleM | states KO | states SingleM |
|---|---:|---:|---:|---:|
| AMT28 | 0.327 | 0.009 | 0.004 | 0.130 |
| C13.5/A13.5 | −0.002 | −0.049 | 0.111 | 0.148 |
| I07N | −0.360 | −0.200 | −0.727 | −0.585 |
| I09N | −0.682 | −0.692 | −1.805 | −2.010 |
| P18 | 0.088 | −0.542 | −0.021 | −0.050 |

Per matched genus (CLR over the 17; Pearson r of the SingleM and KO CLR across samples; held-out R² KO / SingleM):

| Genus | r | R² KO | R² SingleM |
|---|---:|---:|---:|
| Marinisoma | 0.680 | 0.603 | −0.258 |
| CACIJG01 | 0.698 | 0.575 | −0.318 |
| UBA3439 | 0.868 | 0.477 | 0.361 |
| Pelagibacter | 0.902 | 0.473 | 0.541 |
| UBA8309 | 0.804 | 0.318 | −0.170 |
| HIMB59 | 0.635 | 0.311 | −0.073 |
| CACNXK01 | 0.781 | 0.294 | −0.073 |
| Marisimplicoccus | 0.882 | 0.278 | −0.140 |
| Prochlorococcus | 0.958 | 0.183 | 0.373 |
| MED-G13 | 0.775 | 0.137 | −0.061 |
| Actinomarina | 0.746 | 0.083 | −0.686 |
| CACNXQ01 | 0.415 | −0.030 | 0.082 |
| TMED112 | 0.709 | −0.097 | −0.056 |
| UBA4421 | 0.785 | −0.260 | −0.164 |
| Luminiphilus | 0.869 | −0.265 | −0.152 |
| SAR86A | 0.826 | −0.286 | −0.148 |
| CACLCV01 | 0.860 | −0.688 | −0.382 |

**Why.** For the two most abundant genera SingleM predicts as well or better: Prochlorococcus 0.373 against 0.183, and
Pelagibacter 0.541 against 0.473. For mid-abundance genera it fails even where the two methods agree well (r 0.68-0.88).
The difference SingleM − KO has cruise structure: share of its variance between cruises, median over genera 0.138.
P18 is the clearest case: mean CLR difference Marinisoma −1.03 (other cruises −0.22 to −0.57), CACIJG01 +0.98 (others
−0.31 to +0.26), Actinomarina −0.89 (others −0.21 to −0.45). So SingleM adds per-cruise offsets that a held-out cruise
cannot learn. This is on top of low-count noise from about 59 markers. Library type does not explain it: P18 is all one
instrument (OBI_2631, 102), as are C13.5 (249) and I07N (235).

## R128. Quick checks: can SingleM be rescued? (2026-12-17; coverage project)

**Request (user, 2026-12-17).** Try cheap variants of the SingleM targets before moving to another profiler.
`scripts/singlem_granite_test.py` options: `--rank family|order`, `--source otu`, `--drop-flagged`. Each variant writes to
`data/results/singlem_granite/<rank>_<source>[_noflag]/`; log `logs/singlem_quick_checks.log`. The `otu` source takes
read counts (`num_hits`) per taxon from SingleM's OTU table, using each OTU's own taxonomy. That is deeper than the
condensed profile, and true counts, so the pseudocount is half a read as on the KO side. The flagged runs are the
8 from `singlem_check.py` (R127). Same 935 samples, 526 tiles (522 without flagged), model as R127.

Matched features (prevalent on both sides, CLR over the shared set), median held-out R²:

| Variant | Features in ≥ 90%, KO / SingleM / both | Matched KO | Matched SingleM | Paired diff, median (IQR) | SingleM higher | Pooled explained, KO / SingleM |
|---|---|---:|---:|---|---:|---|
| genus, profile (R127) | 350 / 25 / 17 | 0.183 | −0.140 | −0.116 (−0.417 to +0.111) | 8 / 17 | 0.113 / −0.025 |
| genus, profile, flagged dropped | 357 / 25 / 17 | 0.201 | −0.096 | −0.110 (−0.382 to +0.103) | 8 / 17 | 0.115 / −0.020 |
| genus, OTU counts | 350 / 85 / 57 | 0.092 | 0.031 | −0.089 (−0.243 to +0.043) | 20 / 57 | 0.189 / 0.077 |
| family, profile | 195 / 28 / 22 | 0.020 | −0.070 | −0.034 (−0.160 to +0.067) | 8 / 22 | 0.115 / 0.028 |
| family, OTU counts | 195 / 78 / 50 | 0.001 | −0.063 | −0.046 (−0.134 to +0.058) | 21 / 50 | 0.031 / −0.027 |
| order, profile | 127 / 18 / 15 | −0.036 | −0.128 | −0.005 (−0.081 to +0.058) | 6 / 15 | −0.014 / −0.019 |

Each side's own feature set (median R²; pooled explained):
- genus OTU: SingleM 85 genera 0.070 (pooled 0.084), against KO prokaryote 0.110 (0.203).
- family profile: SingleM −0.077 (0.002), KO 0.008 (0.039).
- order profile: SingleM −0.130 (−0.040), KO 0.039 (0.076).
- family OTU: SingleM −0.025 (−0.026).

NMF states (k = 8), pooled explained, KO / SingleM:

| Variant | KO | SingleM |
|---|---:|---:|
| genus profile (R127) | 0.194 | 0.131 |
| genus profile, flagged dropped | −0.040 | 0.154 |
| genus OTU | 0.194 | 0.069 |
| family profile | −0.101 | 0.190 |
| family OTU | −0.101 | −0.074 |
| order profile | −0.081 | 0.129 |

**Reading.**
- **The OTU counts close most of the gap at genus.** Paired difference −0.089 against −0.116; 57 matched genera instead
  of 17; median 0.031 against KO 0.092. Still 0.06 short of KO, and the bar is 0.02.
- **Coarser ranks shrink the gap mostly because the KO side loses skill too.** At order, KO's matched median is
  −0.036. Granite's genus-level signal is not recovered.
- **Dropping the 8 flagged runs changes nothing** (paired difference −0.110).
- **The NMF state score is unstable.** The KO states move from 0.194 to −0.040 when 4 tiles are removed (flagged
  dropped), and between ranks. A single k = 8 NMF fit on ~500 tiles is not a stable yardstick. It needs several seeds
  and matched states before it can be part of the bar. The per-feature matched R² is stable: KO matched 0.183 → 0.201
  without the flagged runs.

**Verdict.** No quick variant passes. The best SingleM version (genus, OTU counts) is still 0.06 below the KO pipeline on
the same genera. Next: a pilot with a whole-read profiler (Kraken2 + Bracken on GTDB, user 2026-12-17).

## R129. 16S amplicons vs KO-pipeline targets through Granite on I07N + I09N (HARMONIZATION.md T1-T7, KO in place of SingleM) (2026-12-17; coverage project)

**Set-up** (`scripts/amplicon_granite_test.py` → `data/results/amplicon_granite/`).
- **Samples.** 440 samples with a 16S amplicon run and a KO-target metagenome in the main model's set (I07N-2018 227,
  I09N-2016 213), on 187 tiles. Prokaryotes only on both sides.
- **Features.** CLR over the features in ≥ 90% of samples on both sides, so both sides have the same columns:
  - genus: 54 genera, GTDB suffixes dropped;
  - rank-matched units: 32 units, from a new cut with the KO pooled genus reads as the second side (tau 0.8; 160 units;
    KO prokaryote genus reads placed in a unit, median 0.876). KO genera named *_X stop at their family.
- **Targets.** Tile means, with no metagenome technical correction (it is a read-depth term for metagenomes), so both
  sides are treated alike.
- **Model.** Granite 32 PCs, ridge with a per-target penalty by inner CV. Two cruises give ~90 tiles each, too few for
  the main model's 64-component PCA. So scaling and PCA are fitted, without targets, on all Bio-GO-SHIP tiles outside
  the held-out part (1,215 tiles minus the test).

Two hold-out designs:
- **cruise:** one cruise held out (T3, two folds; inner CV over 5 latitude blocks of the training cruise);
- **blocks:** both cruises pooled, 5 latitude blocks held out in turn (inner CV over the other blocks).

The merging test (T6) trains on 16S and scores against KO on the held-out part:
- "16S raw": 16S CLR as is;
- "16S + offset": shifted by the per-feature mean KO − 16S difference over the training pairs.

| Test | Features | Median R² pooled | Median R² within cruise | Pooled explained |
|---|---:|---:|---:|---:|
| genus, cruise: 16S → 16S | 54 | −1.137 | −0.114 | −2.027 |
| genus, cruise: KO → KO | 54 | −0.831 | −0.113 | −2.045 |
| genus, cruise: 16S raw → KO | 54 | −3.830 | −0.125 | −5.285 |
| genus, cruise: 16S + offset → KO | 54 | −0.891 | −0.125 | −2.139 |
| genus, blocks: 16S → 16S | 54 | −0.030 | −0.046 | −0.030 |
| genus, blocks: KO → KO | 54 | 0.014 | −0.047 | −0.102 |
| genus, blocks: 16S raw → KO | 54 | −1.056 | −0.040 | −2.859 |
| genus, blocks: 16S + offset → KO | 54 | −0.053 | −0.060 | −0.080 |
| units, cruise: 16S → 16S | 32 | −1.515 | −0.298 | −1.866 |
| units, cruise: KO → KO | 32 | −1.091 | −0.223 | −1.718 |
| units, cruise: 16S raw → KO | 32 | −3.174 | −0.178 | −5.568 |
| units, cruise: 16S + offset → KO | 32 | −1.051 | −0.178 | −1.715 |
| units, blocks: 16S → 16S | 32 | −0.039 | −0.057 | −0.029 |
| units, blocks: KO → KO | 32 | −0.085 | −0.124 | −0.065 |
| units, blocks: 16S raw → KO | 32 | −1.929 | −0.044 | −4.315 |
| units, blocks: 16S + offset → KO | 32 | −0.071 | −0.095 | −0.060 |

Per-feature pooled R² (blocks design) is in `feature_r2.csv`. The best KO → KO genera are GCA-002684695 0.470,
CACNXQ01 0.352, AG-339-G14 0.320 and MGIIa-L3 0.301; 16S → 16S for the same genera: 0.007, −0.361, −0.091, −0.127.

**Reading.**
1. **This test bed has almost no Granite signal, even for the KO pipeline.** With one cruise held out, every target
   fails (KO → KO median −0.831), because training on one Indian Ocean cruise does not carry over to the other. With
   latitude blocks, KO → KO is about zero (genus 0.014, units −0.085). Two cruises and 187 tiles are too few and too
   alike to rank 16S against KO on Granite skill. Even the full 935-sample set gives modest genus skill (R127: median
   0.110).
2. **What it does show: 16S needs the per-feature offset.** Uncorrected 16S used as KO training data is far worse than
   anything else (genus blocks −1.056; units −1.929), because the 16S / metagenome log-ratio differs by feature (copy
   number, primers). With the offset learned from the paired training samples, 16S training data scores about the same
   as KO training data (genus blocks −0.053 against 0.014; units −0.071 against −0.085). The within-cruise columns
   agree: the offset removes a level, not a pattern.
3. **Rank-matched units vs genus:** no difference at this power level.

**What would test it properly.** The realistic use is adding a 16S study to the KO-trained model. So: train on the other
cruises' KO targets plus I07N / I09N as either KO or 16S + offset, and score the I07N / I09N latitude blocks against KO.
That gives the model its full signal and asks whether 16S-derived data substitute for metagenomes. Not run yet.

## R130. Whole-read profiler pilot: Kraken2 + Bracken on GTDB r226, set up (2026-12-17; coverage project; not run)

**Why.** SingleM fails the R119 bar (R127), and no quick variant rescues it (R128). Its ~59 marker genes give few reads
per mid-abundance genus and per-cruise offsets. A profiler that classifies every read should behave more like the KO
pipeline, which maps all reads. The user chose Kraken2 (2026-12-17): the download, not the profiling time, is the
limit now.

**Database.** Prebuilt Kraken2 + Bracken index of GTDB r226 species representatives (Langmead index zone, AWS; "Latest:
October 2026 update" table). Entry `k2_gtdb_genome_reps_20250609`: built 2025-06-09, archive 500.9 GB, index 644.0 GB,
Bracken k-mer distributions for 50, 75, 100, 150, 200, 250 and 300-mers. One GTDB release behind SingleM
(r232); r226 is the newest prebuilt Kraken2 GTDB index. The older GTDB r220 build (387 GB archive, 497 GB
index) was not chosen. The index lives in RAM, so profiling needs nodes with more than ~680 GB; the setup job prints
node memory per partition.

**Jobs** (CLUSTER.md X17):
- `cluster/setup_kraken2.sbatch` (service): conda env (kraken2, bracken); resumable download; unpack; MD5 check against
  the published list; archive deleted after the check.
- `cluster/kraken2_profile.sbatch` (morrill, one whole node per array task). The index is read into the page cache
  once per task, then `kraken2 --memory-mapping --paired --confidence 0.1`, then Bracken at genus, family and order
  (read length 150, threshold 10). Outputs go to `data/external/<set>/kraken2/<run>/`.
- Reads: the public Bio-GO-SHIP set again, first 5 M read pairs per run (~0.7 TB; the full set is 1.60 TB). The reads
  were deleted after SingleM (DELETE_FASTQ=1). The KO pipeline used each library's full depth (median 11.3 M pairs),
  so the pilot is slightly disadvantaged for rare genera.

**Test.** `scripts/singlem_granite_test.py --source kraken2` (and `--rank family|order`): Bracken read counts, then the
same targets, model and matched-genus comparison as R127 / R128. The bar is unchanged: median R² on matched genera
within 0.02 of the KO pipeline. NMF states are reported but not judged, because they are unstable (R128). *(Superseded by R131: states are now the paper's fixed five, and are judged; reads now 20 M pairs for all sets, R133.)*

## R131. The state swing was the state definition, not the CV: on the paper's fixed states SingleM matches the KO pipeline (2026-12-17; coverage project)

**Question (user).** R128's KO-pipeline state scores moved from 0.194 to −0.040 when 4 tiles were dropped. Is 5× CV
needed, or is this test done differently from the paper's?

**Hold-out: the same as the paper.** The paper scores Granite by leaving one cruise out at a time
(`main_model.loco`). The ridge penalty is chosen by leave-cruise-out inside the training cruises. The R127/R128 test
uses exactly this. The paper's only 5-fold split is an early test, before tiles were pooled, with folds by cruise
(old RESULTS line 466). The "10 splits × 5 repeats" in the paper is the gene-grouping analysis of R² (fig. 1e), not a
Granite fit. Repeating the CV would not help: the hold-out is deterministic.

**What differed: the states.**

| | Paper (R85, `ko_community_nmf.py`) | R127/R128 test |
|---|---|---|
| k | 5 (chosen by a k-scan; stability 0.995) | 8 (paper stability at k = 8: 0.909) |
| Genera | 648 genera + "other", technical part removed, softmax back to shares | genera in ≥ 50% of samples, per source |
| Fit | NMF on training tiles per fold; held-out tiles projected; states matched to the all-tile fit (Hungarian on cosine) | one NMF fit per source and per variant, unmatched |

So every R128 variant (other rank, other sample set, other profiler) defined new states. The "state R²" then
scored different targets each time, and a k = 8 fit on a shifted sample set can split or merge a state. The swing
measures the target definition, not the model or the CV.

**Fix (`singlem_granite_test.py --states paper`, now the default).**
- Both sources are projected onto the paper's five Hellinger states (`data/results/ko_composition/nmf/nmf_components_hel_k5.csv`):
  - Archaea + Bacteria rows only (514 genera, exact GTDB names);
  - square-root shares over those genera;
  - non-negative least squares on the fixed components;
  - weights scaled to fractions.
- The states are then the same objects for every source and variant.
- Granite, targets and hold-out are as in R127; `--only-states` skips the genus sets.

**Coverage of the state genera:**

| Source | State genera present | Share of the source's reads on them (median, IQR) |
|---|---:|---|
| KO pipeline | 514 of 514 | 0.997 (0.996–0.998) |
| SingleM profile | 345 of 514 | 0.883 (0.866–0.898) |
| SingleM OTU counts | 448 of 514 | 0.841 (0.820–0.858) |

**Same states on both sides.** Pearson r of the SingleM vs KO state fractions, per sample (935 samples):

| Source | c1 | c2 | c3 | c4 | c5 |
|---|---:|---:|---:|---:|---:|
| SingleM profile | 0.961 | 0.953 | 0.983 | 0.974 | 0.995 |
| SingleM OTU | 0.964 | 0.971 | 0.983 | 0.985 | 0.994 |

Mean fractions (c1–c5):
- KO: 0.257, 0.124, 0.208, 0.359, 0.051
- SingleM profile: 0.304, 0.062, 0.251, 0.324, 0.059
- SingleM OTU: 0.286, 0.085, 0.224, 0.334, 0.071

SingleM puts less weight on c2.

**Granite skill on the fixed states.** Pooled explained variance over the five fractions, leave-cruise-out:

| Variant | Tiles | KO pipeline | SingleM | SingleM − KO |
|---|---:|---:|---:|---:|
| profile | 526 | 0.556 | 0.573 | +0.017 |
| profile, 8 flagged runs dropped | 522 | 0.561 | 0.579 | +0.018 |
| OTU counts | 526 | 0.556 | 0.572 | +0.016 |
| OTU counts, flagged dropped | 522 | 0.561 | 0.578 | +0.017 |

Per-state R² (c1–c5):

| Source | c1 | c2 | c3 | c4 | c5 |
|---|---:|---:|---:|---:|---:|
| KO, all runs | −0.02 | 0.28 | 0.74 | 0.70 | 0.56 |
| KO, flagged dropped | −0.01 | 0.30 | 0.74 | 0.70 | 0.57 |
| SingleM profile | 0.13 | 0.31 | 0.74 | 0.73 | 0.56 |
| SingleM profile, flagged dropped | 0.14 | 0.33 | 0.74 | 0.73 | 0.57 |
| SingleM OTU | 0.14 | 0.35 | 0.73 | 0.76 | 0.51 |
| SingleM OTU, flagged dropped | 0.15 | 0.37 | 0.73 | 0.76 | 0.52 |

Median state R² by held-out cruise (KO / SingleM):

| Cruise | profile | profile, flagged dropped | OTU | OTU, flagged dropped |
|---|---|---|---|---|
| AMT28 | 0.381 / 0.433 | 0.380 / 0.435 | 0.381 / 0.448 | 0.380 / 0.450 |
| C13.5/A13.5 | 0.566 / 0.530 | 0.577 / 0.536 | 0.566 / 0.581 | 0.577 / 0.586 |
| I07N | −0.396 / −0.161 | −0.373 / −0.144 | −0.396 / −0.253 | −0.373 / −0.306 |
| I09N | −0.412 / −0.182 | −0.446 / −0.161 | −0.412 / −0.070 | −0.446 / −0.061 |
| P18 | 0.555 / 0.558 | 0.566 / 0.569 | 0.555 / 0.497 | 0.566 / 0.511 |

For comparison, the R127 refit states (k = 8): KO 0.194, SingleM 0.131. R128 KO refits: 0.194, −0.040, −0.101.

**Conclusions.**
1. **The state swing is gone.** On fixed states the KO score moves by 0.005 when the 8 flagged runs (4 tiles) are
   dropped (0.556 → 0.561). Repeated or 5× CV is not needed. Target sets must be fixed before profilers are compared.
2. **On the paper's states SingleM passes the R119 bar.** It is +0.016 to +0.018 above the KO pipeline in pooled
   state skill, and its fractions correlate 0.95–0.995 with the KO ones. This is the paper's route: Granite → community
   state → genes (R85). For that route, SingleM gives the targets the paper uses.
3. **The genus-level failure stands** (R127/R128: matched genera, KO 0.183 vs SingleM −0.140). SingleM sees too few
   genera per sample to predict single mid-abundance genera. Whether that matters depends on which targets the coverage
   project needs. States would work now. Single genera need Kraken2 (R130) or the KO pipeline.
4. **I07N and I09N are the hard cruises for every source.** Their state R² is negative for KO and SingleM alike, and
   their genus R² was negative in R127 (KO current: I07N −0.208, I09N −0.440). This matters for the 16S test (R132),
   whose pairs come only from these two cruises.

Outputs: `data/results/singlem_granite/genus_profile_paperstates/`, `genus_profile_noflag_paperstates/`,
`genus_otu_paperstates/`, `genus_otu_noflag_paperstates/` (scores.csv, by_cruise.csv, summary.txt).

## R132. 16S with the other cruises' KO model (2026-12-17; coverage project)

**Why.** R129 trained only on the 440 I07N/I09N pairs, too few for any target, KO included. The user asked for the
realistic case: a KO-trained model from the other cruises, with the 16S study added.

**Setup** (`scripts/amplicon_transfer_test.py`):
- **Targets:** the R129 genus set, 54 prokaryote genera in ≥ 90% of the pairs on both sides (base names). CLR over
  that set, pseudocount half a read.
  - Other cruises: KO-pipeline genus counts (`genus_counts.tsv`), libraries mapped to samples as in
    `build_ko_targets.py`.
    - 1,516 samples, 1,015 tiles, 11 cruises with tiles.
    - Tiles per cruise: C13.5/A13.5 216, A16N-2023 174, I05-2023 141, A13.5-2024 93, P02-2022 89, I09N-2025 84, P18 64,
      GOMECC4 53, AMT28 46, HLY2202-2022 32, I08S-2024 23.
    - I07N-2018 and I09N-2016 are left out completely.
  - The 54 genera are present in a median 0.989 of those samples (lowest: TMED144, 0.837).
- **Test tiles:** the 187 paired tiles (I07N 142, I09N 45), in 5 latitude blocks pooled over both cruises (as R129
  "blocks").
- **Model:**
  - embedding scaling and 64-component PCA fitted on the training tiles; first 32 PCs;
  - ridge, penalty per genus by leave-cruise-out over the training cruises;
  - tile-averaged targets without technical correction (as R129). One run uses technically corrected KO targets for
    the other cruises.
- **Designs:**
  - others → KO: other cruises only, scored against the paired tiles' KO. Also scored against their 16S.
  - others + KO: adds the paired tiles of the other 4 blocks with KO targets. This is the reference.
  - others + 16S offset: adds them with 16S targets plus a per-genus offset (mean KO − 16S over those tiles).
  - others + 16S raw: the same without the offset.

**Results** (54 genera, 187 tiles; median genus R²):

| Training | Scored against | Pooled | Within cruise | Explained (pooled) | I07N | I09N |
|---|---|---:|---:|---:|---:|---:|
| others | KO | −0.364 | −0.074 | −0.274 | −0.783 | −0.535 |
| others (tech-corrected) | KO | −0.382 | −0.067 | −0.256 | −0.722 | −0.564 |
| others | 16S | −1.430 | −0.112 | −2.976 | −1.847 | −1.939 |
| others + local KO | KO | −0.137 | −0.045 | −0.080 | −0.497 | −0.377 |
| others + local 16S + offset | KO | −0.188 | −0.048 | −0.101 | −0.508 | −0.444 |
| others + local 16S raw | KO | −0.380 | −0.055 | −0.450 | −0.691 | −1.007 |

**Per genus, pooled R²** (best genera under others + KO; the full table is in `genus_r2.csv`):

| Genus | others → KO | + KO | + 16S offset | + 16S raw |
|---|---:|---:|---:|---:|
| AG-339-G14 | 0.461 | 0.503 | 0.491 | 0.252 |
| MGIIa-L3 | 0.345 | 0.390 | 0.384 | 0.092 |
| GCA-002684695 | 0.096 | 0.353 | 0.281 | 0.396 |
| CACIIZ01 | 0.203 | 0.322 | 0.344 | 0.330 |
| MGIIb-N1 | 0.004 | 0.257 | 0.248 | −0.840 |
| CACNXQ01 | 0.174 | 0.228 | 0.182 | 0.235 |
| MED-G09 | 0.087 | 0.219 | 0.108 | 0.021 |
| GCA-2862715 | 0.147 | 0.201 | 0.192 | 0.174 |
| Prochlorococcus | −0.615 | −0.247 | −0.183 | −0.230 |
| Pelagibacter | −0.052 | −0.087 | −0.142 | −2.081 |
| UBA5951 (worst) | −3.183 | −2.236 | −2.169 | −1.643 |

**Conclusions.**
1. **Even the full KO model does not transfer to I07N/I09N** (median −0.364; within cruise −0.074). This is the R127 and
   R131 picture for these two cruises: a level offset plus a weak pattern. Technical correction does not change it
   (−0.382). These cruises cannot show positive skill. They can only show whether 16S stands in for KO.
2. **16S with the offset nearly stands in for local KO.** Adding the 16S study with the offset improves the
   other-cruise model from −0.364 to −0.188 (pooled) and from −0.274 to −0.101 (explained). Adding the same tiles as
   KO reaches −0.137 and −0.080. So 16S + offset recovers 0.176 of the 0.227 gain that local KO gives (78%, median
   genus R²), or 0.173 of 0.194 (89%, explained variance).
3. **Raw 16S is no help.** Without the offset, adding 16S gives −0.380, no better than no local data (−0.364). The
   other-cruise model scored directly against 16S is far off (−1.430): the per-genus 16S/metagenome ratio (copy
   number, primers) must be learned from paired samples. This confirms R129.
4. **Implication for merging:** a 16S study is useful when part of it has paired metagenomes to learn the per-genus
   offset. Without pairs, it would need an offset carried over from another study (not tested yet; that would be
   the next check).

Outputs: `data/results/amplicon_transfer/{scores.csv, genus_r2.csv, summary.txt}`.

## R133. Re-download of every set for Kraken2 (2026-12-17; coverage project)

**Why.** `singlem_profile.sbatch` ran with DELETE_FASTQ=1, so the reads of SingleM-profiled runs are gone. Kraken2 needs
them again, in every set that may be profiled (user, 2026-12-17).

**Job changes** (`cluster/download_reads.sbatch`):
- `SETS` defaults to all five sets: biogoship_public, tara_pacific, emo_bon, jgi_flinkstrom, faire_metagenomes.
- `SKIP_PROFILED` defaults to 0. `SKIP_PROFILED=1` (= singlem) or `kraken2` skips runs that profiler finished.
- New `--status` mode (login node, no download) reports, per set:
  - runs fully on disk and verified (at the requested `SUBSAMPLE_PAIRS`, or full);
  - partial runs, missing runs, and runs cut at another N;
  - SingleM and Kraken2 done marks;
  - GB on disk, and free space.

**Cap.** 20 M read pairs per run for every set. This matches the external sets' earlier runs. The Bio-GO-SHIP libraries
have a median of 11.3 M pairs, so most are taken whole. This replaces the 5 M pilot cap in R130.

**Full sizes** (local copies of the run lists; FAIRe's list will change):

| Set | Runs | Full size (TB) | Median per run (GB) |
|---|---:|---:|---:|
| biogoship_public | 935 | 1.59 | 1.5 |
| tara_pacific | 84 | 1.74 | 19.6 |
| emo_bon | 131 | 1.19 | 9.1 |
| jgi_flinkstrom | 90 | 0.53 | 4.8 |
| faire_metagenomes | 332 | 2.30 | 3.2 |

The 20 M cap cuts the large sets (Tara, EMO BON) most. In R31 the three external sets came to about 0.63 TB at 20 M
pairs, against 3.5 TB in full. The Kraken2 index needs 644 GB more on disk, plus the 501 GB archive until the MD5 check
passes.

**Commands:** CLUSTER.md X17.

## R134. Do 16S samples land on the same community states as their metagenomes? (2026-12-17; coverage project)

**Why (user).** The end product is a global map of NMF community-state fractions, with the R² of each state. To
merge 16S, 18S and metagenomes, every sample must be expressed in the same states. Are the 16S states the same?

**Setup** (`scripts/amplicon_states_check.py`):
- The 440 I07N/I09N pairs, each with 16S genus shares and KO-pipeline genus shares (exact GTDB names).
- Both sides projected onto the paper's five Hellinger states (prokaryote rows, as R131).
- 16S also after a per-genus offset: the median log(KO / 16S) ratio over pairs where both sides detect the genus,
  learned on the other cruise and applied to this one.

**Coverage.**
- State genera present: KO 514 of 514; 16S 211 of 514.
- Share of reads on state genera (median): KO 0.998; 16S 0.834.
- Share of each state's profile (sum of squared loadings) on genera that 16S detects: c1 0.948, c2 0.578, c3 0.713,
  c4 0.793, c5 0.550.

**Agreement with the KO state fractions** (per-sample Pearson r and mean absolute error, c1–c5):

| Source | r | MAE |
|---|---|---|
| 16S raw | 0.502, 0.612, 0.908, 0.836, 0.175 | 0.261, 0.090, 0.088, 0.129, 0.040 |
| 16S + offset from the other cruise | 0.302, 0.490, 0.817, 0.744, −0.078 | 0.059, 0.068, 0.062, 0.082, 0.012 |

**Mean state fractions** (c1–c5):

| Source | c1 | c2 | c3 | c4 | c5 |
|---|---:|---:|---:|---:|---:|
| KO | 0.290 | 0.098 | 0.129 | 0.481 | 0.003 |
| 16S raw | 0.550 | 0.008 | 0.043 | 0.357 | 0.042 |
| 16S + offset | 0.291 | 0.061 | 0.144 | 0.493 | 0.011 |

**Same dominant state as the KO side:** 16S raw 0.107; 16S + offset 0.848.

**16S raw r by cruise** (c1–c5):
- I07N-2018 (227 pairs): 0.642, 0.679, 0.890, 0.834, 0.340
- I09N-2016 (213 pairs): 0.678, 0.404, 0.928, 0.864, 0.177

c5 is nearly absent from these two cruises (KO mean 0.003), so its r means little here.

**Conclusions.**
1. **Raw 16S does not give the same states.** It puts 0.55 into c1 (KO 0.29) and almost nothing into c2 and c3, so
   the dominant state is wrong in 89% of samples. Primer bias and copy number change the genus shares.
2. **A per-genus offset fixes the levels but not the variation.** The mean fractions match KO after the offset, and
   the dominant state agrees in 85% of samples. But the sample-to-sample correlation drops (c1 0.50 → 0.30), so a
   per-genus correction learned on one cruise is noisy on the next.
3. **16S sees only part of some states:** 58% of c2's profile and 55% of c5's. A projection cannot recover the rest.
4. **So the states must be built for the merge, not projected afterwards.** SingleM gives the same states as the KO
   pipeline (R131, r 0.95–0.995). 16S needs either a shared model with a per-source genus scaling learned from paired
   samples, or a direct mapping from 16S composition to state fractions trained on pairs.

## R135. State → bacteria: genera predicted through the community states (2026-12-17; coverage project)

**Question (user).** Satellites predict community states best (R131). Can Granite predict the states and map them back
to bacteria, and does that rescue SingleM's genus-level failure?

**Method** (`scripts/singlem_granite_test.py --route`; the paper's R85 route):
- Per held-out cruise, regress the training tiles' genus CLR targets on their observed state fractions (the paper's
  five fixed states, R131). OLS without an intercept, since the fractions sum to 1.
- Route: apply that map to the held-out tiles' Granite-predicted fractions.
- Oracle: apply it to their observed fractions.
- Direct: Granite predicts each genus itself (R127).
- 526 tiles, leave-cruise-out.
- Hybrid (the end-product case): SingleM's state fractions, mapped onto the KO pipeline's genera. Satellite and
  SingleM give the states; the metagenome reference gives the state → bacteria map.

**First run discarded.** With an intercept, the map was near-collinear (fractions sum to 1). Its large, cancelling
coefficients gave route R² around −10⁶ on predicted fractions. Fixed by dropping the intercept.

**Results, SingleM profile variant** (median genus R²; pooled explained in brackets):

| States → genera | Genera | Direct | Route | Oracle |
|---|---:|---:|---:|---:|
| KO → KO prokaryote | 350 | 0.110 (0.203) | 0.202 (0.260) | 0.237 (0.234) |
| KO → matched KO | 17 | 0.183 (0.113) | 0.239 (0.140) | 0.393 (0.184) |
| SingleM → SingleM | 25 | −0.074 (0.028) | 0.052 (0.123) | −0.028 (0.121) |
| SingleM → matched SingleM | 17 | −0.140 (−0.025) | 0.014 (0.092) | −0.056 (0.123) |
| **SingleM → KO prokaryote (hybrid)** | 350 | 0.110 (0.203)* | **0.193 (0.253)** | 0.256 (0.262) |
| **SingleM → matched KO (hybrid)** | 17 | 0.183 (0.113)* | **0.229 (0.130)** | 0.405 (0.263) |

**Results, SingleM OTU-count variant:**

| States → genera | Genera | Direct | Route | Oracle |
|---|---:|---:|---:|---:|
| KO → KO prokaryote | 350 | 0.110 (0.203) | 0.202 (0.260) | 0.237 (0.234) |
| KO → matched KO | 57 | 0.092 (0.189) | 0.207 (0.253) | 0.217 (0.142) |
| SingleM → SingleM | 85 | 0.070 (0.084) | 0.140 (0.136) | 0.139 (0.004) |
| SingleM → matched SingleM | 57 | 0.031 (0.077) | 0.113 (0.126) | 0.008 (−0.043) |
| **SingleM → KO prokaryote (hybrid)** | 350 | 0.110 (0.203)* | **0.178 (0.246)** | 0.247 (0.244) |
| **SingleM → matched KO (hybrid)** | 57 | 0.092 (0.189)* | **0.215 (0.238)** | 0.246 (0.168) |

\* Direct for the hybrid rows is KO direct: Granite trained on the KO genera themselves, i.e. the original profiler.

**Paired per-genus comparisons:**

| Comparison | Profile (17 genera) | OTU (57 genera) |
|---|---|---|
| Route beats direct, KO → KO prokaryote (350) | 243 of 350, median +0.053 | same |
| Route beats direct, SingleM → own genera | 19 of 25, median +0.071 | 58 of 85, median +0.061 |
| SingleM route − KO direct (matched) | median +0.001, SingleM higher for 9 of 17 | median −0.005, 28 of 57 |
| SingleM route − KO route (matched) | median −0.128 (IQR −0.283 to +0.121), higher for 7 | median −0.096 (IQR −0.277 to +0.035), higher for 17 |
| Hybrid route − KO route (matched) | median −0.010 | median −0.017 |
| Hybrid route − KO direct (matched) | median +0.031 | median +0.043 |

**Per genus, matched set, profile variant** (R²):

| Genus | KO direct | KO route | SingleM direct | SingleM route |
|---|---:|---:|---:|---:|
| Marinisoma | 0.603 | 0.611 | −0.258 | −0.002 |
| CACIJG01 | 0.575 | 0.594 | −0.318 | 0.036 |
| UBA3439 | 0.477 | 0.465 | 0.361 | 0.460 |
| Marisimplicoccus | 0.278 | 0.450 | −0.140 | 0.159 |
| Actinomarina | 0.083 | 0.411 | −0.686 | 0.142 |
| HIMB59 | 0.311 | 0.381 | −0.073 | 0.098 |
| Pelagibacter | 0.473 | 0.350 | 0.541 | 0.477 |
| UBA8309 | 0.318 | 0.341 | −0.170 | −0.098 |
| CACNXK01 | 0.294 | 0.239 | −0.073 | −0.019 |
| Prochlorococcus | 0.183 | 0.239 | 0.373 | 0.419 |
| MED-G13 | 0.137 | 0.213 | −0.061 | −0.051 |
| UBA4421 | −0.260 | −0.075 | −0.164 | −0.203 |
| CACNXQ01 | −0.030 | −0.094 | 0.082 | 0.158 |
| SAR86A | −0.286 | −0.107 | −0.148 | 0.014 |
| TMED112 | −0.097 | −0.150 | −0.056 | −0.085 |
| Luminiphilus | −0.265 | −0.390 | −0.152 | −0.264 |
| CACLCV01 | −0.688 | −0.443 | −0.382 | −0.337 |

The OTU-variant table for all 57 genera is in `route_genus_r2.csv`.

**Conclusions.**
1. **Going through the states beats direct genus prediction, for every source.** KO: 0.110 → 0.202 over 350 genera
   (243 of 350 improve). SingleM: −0.074 → 0.052 (profile), 0.070 → 0.140 (OTU). This repeats R85 (genes) for genera.
2. **SingleM through the states reaches the original profiler's direct level** on matched genera (paired median +0.001
   and −0.005). It still trails the KO pipeline's own route (−0.128 / −0.096), because SingleM's genus values are
   noisier targets: its oracle is low (−0.056 / 0.008).
3. **The hybrid works.** SingleM's states, mapped onto genera with the metagenome reference's map, match the KO
   route: 0.193 vs 0.202 on 350 genera; paired −0.010 / −0.017 on matched genera. They beat the original KO direct
   prediction by +0.031 / +0.043. The map is learned only on training cruises, so this is a fair hold-out.
4. **This is the end product's design.**
   - Any data type gives state fractions: SingleM matches KO (R131). 16S needs a shared-state method (R134).
   - Granite predicts the fractions.
   - The state → bacteria map comes from the metagenome reference.
   - Genus layers then follow from the state layers, at about the KO pipeline's skill.
5. **Oracle below route in some rows** (e.g. SingleM OTU → own genera: oracle explained 0.004, route 0.136). The
   observed held-out fractions carry cruise-level noise that the map amplifies. Granite's predicted fractions are
   smoother. Read the oracle as a noisy ceiling.

Outputs: `data/results/singlem_granite/genus_profile_paperstates_route/` and `genus_otu_paperstates_route/`
(route_scores.csv, route_genus_r2.csv, scores.csv, genus_r2.csv, matched_r2.csv, by_cruise.csv, summary.txt).

**R133 addendum (2026-12-17).** Downloads are the limiting step (user). The failure list is now per job
(`logs/download_reads_failed_<jobid>.txt`), so one download job per set can run side by side (CLUSTER.md X17). Before,
each job emptied a shared failure list when it started.

## R136. Paired amplicon + metagenome material by primer set: download lists (2026-12-17; coverage project)

**Why (user, 2026-12-17).** The amplicon bias is set mostly by the protocol (marker, region, primers). One or a few
paired studies per common primer set can calibrate it. After that, any amplicon study using those primers can be
added. 18S matters too: SingleM covers only Bacteria + Archaea, and the final states need the eukaryotic part.

**Method** (`scripts/build_paired_amplicons.py`):
- **Candidates:** FAIRe candidate samples (R121: 2016 or later, surface or depth not given, at sea) and their ENA runs.
  - Metagenome run: WGS / WGA / OTHER, metagenomic, Illumina, paired, ≥ 1 M reads.
  - Amplicon run: library_strategy AMPLICON.
- **Marker, in order of trust:**
  1. a marker suffix on the library name or sample title (`_16S`, `_18S`, `_nifH`, `_COI`, ...);
  2. the ENA experiment title (e.g. "16SV4V5 amplification ... (515F-Y/926R primers)");
  3. FAIRe assay text.
  - Other genes (nifH, COI, ITS, ...) are "other".
  - 16S+18S means one run names both markers.
- **Region and primers:** from the same texts. Bio-GO-SHIP's 16S is filled as V4-V5, 515Y/926R (R122).
- **Pair:** same site-day (lat/lon to 0.01°, about 1 km, and the date). "Same sample" when both runs belong to one
  FAIRe sample.
- **Our own sets, from ENA directly:**
  - Tara Pacific: amplicon runs of the same ENA sample as each metagenome.
  - EMO BON: amplicon runs whose sample title matches the metagenome's (`_metag` swapped for the marker; blanks
    dropped).
- **ENA query counts:**
  - 2,788 FAIRe amplicon runs queried; the ENA text resolved the marker for 2,186.
  - Tara Pacific: 177 amplicon runs on its 84 metagenome samples.
  - EMO BON: 87 amplicon runs after blanks, 11 paired with a metagenome of the same filter; 187 EMO BON metagenome runs
    are in ENA.

**Overall.**
- 1,450 candidate site-days have a metagenome and 8,132 have an amplicon run. 1,068 have both (2,976 amplicon runs).
- The candidate runs with ENA metadata: 50,543. Metagenome 3,183; amplicon 41,116.
- FAIRe text alone gives the amplicon markers as: unknown 20,358, 16S 11,921, unresolved (16S+18S study) 6,058,
  18S 2,779.

**Paired material per primer set** (site-days with both; same-sample site-days; amplicon runs; amplicon studies):

| Marker | Region | Primers (top) | Site-days | Same sample | Runs | Studies | Latitude |
|---|---|---|---:|---:|---:|---:|---|
| 16S | V4-V5 | 515Y/926R (515F-Y, 515FB) | 554 | 551 | 822 | 8 | −31.0 to 70.4 |
| 18S | V9 | 1389F/1510R | 82 | 82 | 88 | 2 | −26.9 to 38.4 |
| 16S | V4 | 515F (Parada)/806R (Apprill); U515/E786 | 19 | 17 | 225 | 4 | 31.0 to 55.3 |
| 16S | V3-V4 | 27F/338R; 319F/806R; 338F/806R; 515F/806R | 8 | 7 | 320 | 3 | 32.5 to 66.6 |
| 16S | not given | – | 34 | 10 | 217 | 9 | −64.8 to 64.2 |
| 16S+18S | not given | (Antarctic study; title "16S and 18S rRNA gene amplicons") | 13 | 0 | 25 | 2 | −67.6 to 83.4 |
| 18S | V1-V2 | SSUF04/SSURmod (EMO BON) | 3 | 0 | 5 | 1 | 42.0 to 43.6 |
| 18S | not given | – | 5 | 0 | 23 | 4 | −34.1 to 50.2 |
| 18S | V4 | – | 1 | 0 | 12 | 1 | 55.3 |
| unresolved | – | Qiita submissions, no marker text | 17 | 17 | 200 | 1 | −34.1 to 50.2 |
| other (nifH, COI ...) | – | – | 823 + 60 | – | 1,014 | – | – |

**Where the 16S V4-V5 pairs come from:**
- Bio-GO-SHIP: 435 site-days, already downloaded (R122).
- Tara Pacific: 50 + 31 site-days (PRJEB52328, PRJEB52329).
- STUDY-80f369f9beaf: 30, near 40.8° N, 2020–2024, same sample.
- STUDY-695554f305bd: 4.
- Three more studies with 1–2 each.

All 18S V9 pairs are Tara Pacific (PRJEB60215 51, PRJEB60216 31; same DNA as the metagenome).

**Download sets** (external layout, `cluster/download_reads.sbatch`):

| Set | Runs | Full size | Notes |
|---|---:|---:|---|
| paired_16s | 1,153 | 28.7 GB | Bio-GO-SHIP's own 458 runs left out (in biogoship_16s) |
| paired_18s | 153 | 13.8 GB | runs marked 16S+18S are in both amplicon sets |
| paired_metagenomes | 521 | 1,488 GB in full; ~714 GB at 20 M pairs | metagenomes of the pairs not already in our five sets |

The lists are versioned in this repo (`external_lists/`); `cluster/env.sh` copies them into the data tree at job start.

**Conclusions.**
1. **Only one primer set has paired material at scale: 16S V4-V5 with 515Y/926R.** Bio-GO-SHIP, Tara Pacific and
   one coastal study give about 120 site-days beyond Bio-GO-SHIP's two cruises, from 2 oceans and several latitudes.
   This is the primer set to build the method on, and it is the most common oceanographic primer set.
2. **18S: Tara Pacific V9 (82 site-days) is the only real paired 18S set.** EMO BON 18S V1-V2 gives 3.
3. **Bio-GO-SHIP's 515Y/926R runs should hold 18S reads too.** These primers amplify 18S V4-V5 as well. Our pipeline
   kept no eukaryote reads (eukaryote share 0.000, R123), probably because the longer 18S fragments do not merge.
   Recovering them (as in the Fuhrman-lab protocol for these primers) would give paired 18S on 435 more site-days
   without any download. It needs an amplicon-pipeline change.
4. **16S V4 (515F/806R) and V3-V4 have 19 and 8 site-days**: enough for a first check of carrying the correction
   across primer sets, not for a full calibration.
5. **Much FAIRe amplicon text is unresolved** (17 Qiita site-days; 34 16S site-days without a region). Better region
   assignment can come from the reads themselves (primer matching in `amplicon_16s.py`) after download.

## R137. Shared NMF for metagenomes + 16S: first test of state merging (2026-12-17; coverage project)

**Why.** R134: projecting 16S onto metagenome states gives the wrong dominant state, and a per-genus offset fixes the
levels but not the pattern. The user's plan: fit states on all data, and place unpaired amplicon studies through a
correction learned once per primer set from paired samples.

**Model** (`scripts/shared_nmf.py`; Hellinger NMF, Frobenius loss, k = 5):
- Metagenome rows: X ≈ W H. The KO-pipeline prokaryote genus shares are the reference.
- 16S rows: X ≈ a · W H diag(d), on the genera 16S measures. d is one bias per genus for this primer set; a is one
  scale per paired sample.
- Paired samples: one W row shared by both halves. This ties d down.
- Fit: masked multiplicative updates, 1,500 iterations, H rows scaled to sum 1.
- Unpaired 16S: placed with H and d fixed (NNLS over the measured genera), then scaled to fractions.
- Genera: the paper's joint_nmf rule, ≥ 0.1% of reads in ≥ 25% of metagenome samples. That gives 96 genera (base
  names), with no "other".
  - Reads on these genera (pairs, median): metagenome 0.957, 16S 0.764.
- 1,990 metagenome samples from 16 cruises; 440 pairs (16S V4-V5, 515Y/926R).
- 16S measures a genus if it detects it in ≥ 5% of the training 16S samples.

**Test.** Each paired cruise in turn plays an unpaired 16S study:
- Training: all metagenomes except the test cruise, plus the other cruise's pairs.
  - I07N test: 1,542 metagenome-only samples + 213 pairs; 227 test pairs; 16S measures 66 of 96 genera.
  - I09N test: 1,524 + 227 pairs; 213 test pairs; 67 of 96.
- The test cruise's 16S placed with H and d; its own metagenomes placed with H; fractions compared per sample.
- Comparisons on the same H:
  - no correction (d = 1);
  - the R134 median share ratio (d = 1/√ratio);
  - shared d, placed with only "reliable" genera (16S vs metagenome √share r ≥ 0.5 over the training pairs);
  - the ceiling: the test metagenomes placed with only the genera 16S measures.
- Seeds: nndsvda plus 3 random inits.

**States** (nndsvda; top genera, almost the same for both test cruises):
- s1 Prochlorococcus, Pelagibacter, CACNXK01, MGIIb-O5
- s2 Pelagibacter, SCGC-AAA076-P13, MGIIa-L1, MAG-121220-bin8
- s3 Pelagibacter, Actinomarina, Parasynechococcus, UBA1014
- s4 Parasynechococcus, Synechococcus, MED-G52, Pelagibacter
- s5 Pelagibacter, AG-339-G14, Prochlorococcus, HIMB59

All four inits give the same five states (permuted) and the same scores to ±0.001. The shared fit is stable.

**Learned d vs the median ratio:**

| | I07N test | I09N test |
|---|---:|---:|
| Pearson r of log d over measured genera | 0.806 | 0.900 |
| SD of log d, shared NMF | 0.82 | 0.79 |
| SD of log d, median ratio | 0.45 | 0.63 |

**Results** (test cruise's 16S vs its metagenomes; same over seeds):

| Test cruise | Method | Median r over states | Mean MAE | Same dominant state |
|---|---|---:|---:|---:|
| I07N-2018 | no correction | 0.638 | 0.088 | 0.097 |
| | median-ratio d | 0.592 | 0.048 | 0.890 |
| | shared NMF d | 0.586 | 0.051 | 0.903 |
| | shared NMF d, genera r ≥ 0.5 | 0.496 | 0.055 | 0.919 |
| | *ceiling: metagenome, 16S genera only* | 0.964 | 0.025 | 0.978 |
| I09N-2016 | no correction | 0.603 | 0.136 | 0.085 |
| | median-ratio d | 0.617 | 0.068 | 0.596 |
| | shared NMF d | 0.618 | 0.064 | 0.596 |
| | shared NMF d, genera r ≥ 0.5 | 0.585 | 0.078 | 0.484 |
| | *ceiling: metagenome, 16S genera only* | 0.987 | 0.014 | 0.977 |

**Per-state r (nndsvda, s1–s5):**

| Test cruise | Method | s1 | s2 | s3 | s4 | s5 |
|---|---|---:|---:|---:|---:|---:|
| I07N | shared NMF d | 0.586 | 0.367 | 0.802 | 0.482 | 0.807 |
| I07N | median-ratio d | 0.592 | 0.368 | 0.818 | 0.544 | 0.823 |
| I07N | no correction | 0.638 | 0.090 | 0.848 | 0.564 | 0.847 |
| I09N | shared NMF d | 0.618 | 0.338 | 0.918 | 0.098 | 0.916 |
| I09N | median-ratio d | 0.617 | 0.322 | 0.928 | 0.138 | 0.930 |
| I09N | no correction | 0.603 | 0.085 | 0.823 | 0.103 | 0.894 |

**16S vs metagenome per genus, across the training pairs** (Pearson r of √shares):

| Training pairs | Median r | Genera with r ≥ 0.5 | Worst genera |
|---|---:|---:|---|
| I09N (for the I07N test) | 0.559 | 39 of 66 | MEDG-81 −0.62, MGIIa-L1 −0.31, UBA9145 0.15, UBA3439 0.16, UBA5951 0.17, AG-430-B22 0.25 |
| I07N (for the I09N test) | 0.703 | 55 of 67 | MEDG-81 −0.06, Luminiphilus 0.09, SAR86A 0.13, UBA5951 0.16, UBA3439 0.26, UBA9145 0.27 |

**Conclusions.**
1. **The shared NMF works and is stable.** Every init gives the same states. The learned bias d agrees with the simple
   median ratio (log r 0.81 / 0.90).
2. **A per-genus correction fixes the levels, not the pattern.** With d, the mean error halves (0.088 → 0.051;
   0.136 → 0.064). The dominant state goes from 10% to 90% correct on I07N, and from 8% to 60% on I09N. The
   sample-to-sample correlation stays about 0.6, as without correction. On these data the shared NMF and the median
   ratio score the same.
3. **Missing genera are not the problem.** Metagenomes restricted to the genera 16S measures still agree at r 0.96 /
   0.99. Leaving out the poorly agreeing genera makes it worse (0.496 / 0.585).
4. **The limit is the per-sample agreement between 16S and metagenome on the same genera** (median per-genus r 0.56 /
   0.70). Some is noise: PCR, MiSeq depth, genus-level assignment of short V4-V5 reads. Some may be that within-cruise
   variation is small on these two tropical Indian Ocean cruises, so correlations are low even when levels agree. A
   per-genus constant cannot fix either.
5. **Next:**
   - Rerun on the Tara Pacific pairs: wider gradients, a second 16S V4-V5 study, and 18S V9 (R136 download).
   - Judge 16S-derived states by what the product needs: Granite's skill on them, not only their per-sample match.
   - Keep the shared NMF as the framework. It lets amplicon samples help define the states, and it extends to 18S and
     to more primer sets (one d each).

Outputs: `data/results/shared_nmf/{scores.csv, d_<cruise>.csv, H_<cruise>.csv, summary.txt}`.
