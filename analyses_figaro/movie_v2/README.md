# movie_v2 — Figaro lines activity and attention movies (V1, V4, IT)

Copies of the drivers in `analyses_figaro/movie/`, edited for the Figaro lines design.
The originals (and `core/rf/*`) are untouched; every changed function has a `_v2` / `_lines_v2` name.

Run: `RUN_MOVIES_V2_F.m` (builds the day-corrected response files on first use, then the 6 movies).
Outputs: `results/fig_figaro/movie_v2_daycorr/{V1,V4,IT}/`, caches in `results/movie_v2_cache_daycorr/`.

## What the Figaro lines set is (checked 2026-10-13)

- 216 stimuli = 18 layouts × target arm (2) × colour (2) × 3 exact repeats
  (stim k, k+8, k+16 are the same bitmap).
- Layout = V1 array (2, 5, 7) × RF distance from the junction (ALLMAT col 3 = 2 / 4 / 6;
  measured RF distance is about 2 / 6 / 10 stimulus widths) × mirror image.
- One width per array (45.9 / 30.8 / 39.3 px); L/w = 10 (col 3 = 2) or 14 (col 3 = 4, 6).
- Code quartets `[1 2 5 6]` / `[3 4 7 8]` and pairs `i <-> i+4` are valid here (same layout, target × colour crossed / colour swap). Unlike thick2, they are correct, but each image enters three times.
- RFs on an arm span about 1–13 widths from the junction (arm fraction 0.1–0.9). With the growth-cone projection, nothing lands beyond the tip of example stim 38 (L/w 14), so the growth-cone frame is kept.
- 3 recording days. Attended / distractor trials per day: 239/273, 604/608, 442/396.

## Changes vs the original movies

| | Original | movie_v2 |
|---|---|---|
| Stimulus groups | fixed `[1 2 5 6]`, `[3 4 7 8]` per block of 8 (54 quartets, repeats separate); activity: pairs `i <-> i+4` | `lines_quartets_F`: 18 layout groups of 12 built from the geometry (balance asserted); activity: one group per layout × target arm (6 stimuli) |
| KNN K (attention) | V1/V4 500, IT 50 | divided by 3 (1/3 of the points after pooling repeats), so the spatial smoothing scale is the same |
| Responses | pooled over days | day-corrected (`build_resp_daycorr_F.m`): per-day offsets over the stimuli recorded on every day are removed. Switch: `UseDayCorrected` |
| IT attention sites | attention-significant only (pTD < 0.1) | every site passing the IT validity/responsiveness gate (`Sel.keep`; `IncludeAllResponsive`); the weights are still |d'|-based, as in V1/V4 |
| IT `ExcludeOverlap` | false | true (same as V1/V4) |

The day correction barely changes anything for this dataset: late T − D V1 0.275 → 0.276, V4 0.560 → 0.548, IT 0.534 → 0.538 (`results/daycorr_check_F.txt`). It is kept on as a safeguard and can be switched off.

## Files

- `lines_quartets_F.m` — layout groups from ALLCOORDS / ALLTAB.
- `build_resp_daycorr_F.m` — per-day and day-corrected `Resp_` / `SNR_capsules_F_d12` files and a T − D check.
- `compute_projected_delta_points_lines_v2.m` — copy of `core/rf/compute_projected_delta_points_allbins.m` with a `quartetMembers` option.
- `plot_projected_activity_lines_v2.m`, `make_activity_movie_wrapper_v2.m` — copies with a `StimGroups` option.
- `Make_{V1,V4,IT}_{activity,attention}_movie_v2.m` — the drivers.
