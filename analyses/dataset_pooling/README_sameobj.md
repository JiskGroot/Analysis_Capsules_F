# Same-object pooling: RF coverage and attentional modulation maps

This README describes how several "Shapes" object-attention datasets are merged
so that the receptive fields (RFs) of all recording sites together cover two
whole animals, and how the late attentional modulation is mapped on (and
around) those animals in V1, V4 and IT. It is written so that someone else
(with or without an AI assistant) can rerun the MATLAB code, or rebuild the
analysis from scratch in another language.

Scripts live in `analyses/dataset_pooling/`. Outputs go to
`results/dataset_pooling/` (caches) and `results/dataset_pooling/sameobj/`
(pooled results and figures).

---

## 1. The idea in one paragraph

All datasets used here show the **same two animals** (a crocodile and a
monkey, made from shared outline templates) on the **same background**, but
at different positions, rotations and scales relative to the RFs. Each
picture is a similarity transform of the templates, so every RF location on
every picture can be mapped back into the animal's own template frame. In
that frame the datasets stack: a body part that no RF saw in one dataset is
seen in another. On each picture the monkey had to trace one animal (the
target) while the other is the distractor; every picture is shown twice, once
with each animal as the target. The attentional effect at a site is the
response when the animal under its RF is the target minus the response when it
is the distractor, on the same picture.

---

## 2. Data

### 2.1 Monkeys, areas, channels

Two monkeys, N (Nilson) and F (Figaro), 1024 channels each (16 Utah arrays x 64).

| Monkey | V1 | V4 | IT |
|---|---|---|---|
| N | 1–512 | 513–768 | 769–1024 |
| F | 1–512 | 833–1024 | 513–832 |

### 2.2 Pools (datasets merged together)

Intact animals and correct trials only.

| Pool | Datasets | Notes |
|---|---|---|
| **grey** | `comp_nat`, `nat_9pos4` | natural animal photos on grey. N `nat_grid4` (file `ObjAtt_comp2`) has no normMUA, so it is not used. |
| **city** | `comp_back100`, `comp_half`, `back_grid4`, `back_grid_half_NEW1` | `comp_back100` and `comp_half` hold city AND jungle trials: keep ALLMAT col 8 == 2 (city). `comp_half` also has chimeras: keep intact trials only. |
| **jungle** | `comp_back100_jungle`, `comp_half_jungle` | the same recordings as city, but trials with ALLMAT col 8 == 1. The `_jungle` suffix only selects trials. |

Placement rules (why the datasets complement each other):
- `comp_*`: the targeted RF sits on growth cone 2/4/6 of one animal; random rotation; scale tied to the RF.
- `nat_9pos4`: 9 RF positions on an arc around the start cue (growth cone 6).
- `back_grid4`: targeted RF on each of 35 growth cones; scale 0.7; random rotation.
- `back_grid_half_NEW1`: the whole picture translated over a 60-point screen grid; angle 0; scale 0.7.

### 2.3 Raw files (server `\\vs03\vs03-vandc-2\Object_attention\Shapes\`)

| File | Content |
|---|---|
| `monkey<M>\ObjAtt_<STEM>_MUA_trials.mat` | `ALLMAT` (one row per trial, all trials), `tb` (time axis, ms) |
| `monkey<M>\ObjAtt_<STEM>_normMUA.mat` | `normMUA` [channel x trial x time], `SNR` [channel x recording day] |
| `monkey<M>\_logs\RANDTAB_ObjAtt_Shapes_<ds>_monkey<M>_*.mat` | design tables per session: `RANDTAB`, `ALLCOORDS.stim_<z>` with start point `s` and end points `t_fig`, `t_back` |
| `monkey<M>\_logs\temp_figs.mat` | animal templates (outlines, cue points, RF anchors, growth cones). Identical for N and F. |
| `_stims\monkey<M>\RFs\...` | V1 RF files used by the stimulus generators |
| `_stims\monkeyF\<folder>\NNN.bmp` | stimulus bitmaps (only for the example pictures in the figures) |
| `_code\cmap_3d.mat` | the purple–white–green colour map |

STEM per dataset: N uses `Shapes_<ds>` for the 2022–23 sets (`comp_nat`,
`comp_back100`, `comp_half`, `nat_9pos4`), otherwise the plain name; F always
uses the plain name.

Local RF maps for V4/IT (THINGS RF mapping, all 1024 channels):
`data/data_mat_thick/THINGS_RF1s_N.mat` and `data/data_mat/THINGS_RF1s_F.mat`
(fields `all_centrex`, `all_centrey`, `all_szx`, `all_szy`, `all_test_corr`).

### 2.4 ALLMAT columns used

| col | meaning |
|---|---|
| 2 | targeted array |
| 3 | growth cone (comp sets) |
| 4 | `fg`: 2 = the RF animal P is the target (and drawn on top), 1 = the other animal is the target |
| 5 | class of P (1 = crocodile, 2 = monkey) |
| 6 | rotation angle |
| 7 | `cc`: which template cue of P is the start point |
| 8 | position index (grid / 9pos sets) **or** background (comp_back100 / comp_half: 1 = jungle, 2 = city) |
| 9 / 10 | correct, day (comp_half and back_grid_half_NEW1: 9 = half flag, 10 = correct, 11 = day) |

---

## 3. Conventions you must get right

- **Screen coordinates** are complex numbers `x + i*y` in pixels, centred on the screen, **y up**.
- **Picture geometry.** A template outline `w` (complex vector) is placed with
  `screen = a*w + b`, or `a*conj(w) + b` when mirrored. Complex `a` holds
  scale and rotation; `b` is the shift. P = the animal the targeted RF was placed
  on; S = the other animal. Stored per trial: `aP, bP, aS, bS, refl`.
- **Back to the template frame:** `w = (loc - b) / a` (take `conj(w)` if that animal is mirrored).
- **True RF frame** (verified with early visual responses, `rf_frame_check.m`, `grid_rf_check.m`):
  - The RF files are not in the frame the stimuli were drawn in. Multiply RF-file positions and radii by a true scale `kT`: N 2022 sets 0.75; N `comp_half` 0.75 x 28.93/25.86; N 2024 sets and all F sets 0.85.
  - F RF files have y pointing down, so flip y for F.
  - `back_grid_half_NEW1` uses its own fit (`grid_rf_frame.mat`: scale, y sign, a per-array shift, and arrays whose RFs could not be localised are removed).
- **Pixels per degree** (only needed for distances in degrees): N 2022 25.86, N comp_half 28.93, 2024 sets (N and F) 22.85, 2025 grid 25.62.
- **Pairing.** Both versions of a picture (fg = 2 and fg = 1) have identical poses. Group trials by the exact pose (`arr, aP, bP, aS, bS, refl`), **not** by stimulus number z: some sets were regenerated per session under the same z.
- **The pixels are not identical everywhere.** The target is always drawn on top, so where the two animals overlap the pixels differ between the two conditions. RFs touching both animals are therefore excluded (section 5, step 11).

---

## 4. Run order

Run from `analyses/dataset_pooling/` in MATLAB. You need read access to vs03. Scripts take their settings from workspace variables; defaults apply when a variable is not set.

```matlab
% 1. Geometry + V1 sites per dataset, and V1 response caches (+ V4/IT caches)
gA_run_cache        % comp sets: cov_build + pool_resp_cache (V1)
gA_run_cache_hi     % comp sets: V4/IT response caches (CH_BLOCK = 'HI')
gB_run_cache        % 9pos / grid sets: cov_build + V1 and V4/IT caches
grid_rf_check       % true RF frame for back_grid_half_NEW1 -> grid_rf_frame.mat

% 2. Pooling, statistics, first maps (writes cache/obs_<M>_<ds>.mat on first run)
POOLS_RUN = {'grey','city','jungle'}; sameobj_pool

% 3. Figures
POOLS_RUN = {'grey','city','jungle'}; SEL = 'day5'; sameobj_coverage   % coverage + late-modulation maps
POOLS_RUN = {'grey','city','jungle'}; SEL = 'day5'; MIN_TR = 5; sameobj_field      % maps including the background
clearvars; SFX = '_tr5_rfk50'; POOLS_RUN = {'grey','city','jungle'}; SEL = 'day5'; sameobj_noclip   % with / without clipping, from the field files

% 4. Optional: time courses and movies
% city/jungle comp sets first need background-specific time courses (~45 min each, reads vs03):
sameobj_tc_cache('N','comp_back100','Shapes_comp_back100',[1 2])   % likewise for comp_half and for F
POOLS_RUN = {'grey','city','jungle'}; SEL = 'day5'; sameobj_traces
```

Set `REBUILD = true` before `sameobj_pool` after any change to the observation
rules (`build_obs`), otherwise the old `cache/obs_*.mat` is reused.

---

## 5. What the code does, step by step

### Stage 1: geometry per trial (`cov_build.m` → `cov_<M>_<ds>.mat`)

1. **Keep trials:** correct and intact. Row numbers into ALLMAT are kept as `trial`; they are also the trial index into `normMUA`.
2. **Find each trial's design row.** Match it to the session design tables (`RANDTAB`/`ALLCOORDS`) on array, growth cone, fg, class, angle (to 0.01°), cc and position. This gives the start point `s` and the end points `t_fig` (attended animal) and `t_back` (other animal).
3. **Solve the poses.**
   - P: template cue `cc` maps to `s`, and the other cue maps to P's end point.
   - S: template cues 1 and 2 map to `s` and S's end point.
   - Mirroring of S follows the generator rule (mirror only if the plain version would cover the targeted RF circle); for `nat_9pos4` it is taken from an image fit.
4. **Find the design scale `k`.** The generators placed the targeted RF on a known template point (`TPL.rf`, a growth cone, or a grid point). Comparing that designed position with the RF-file median per array gives the scale `k` that this dataset's design used.
5. **Store V1 sites.** Centre `c` and radius `r` in the design frame (= RF file x `k`), plus array and channel.

Output: `T` (one row per kept trial: `z day fg cls cc cones pos arr aP bP aS bS refl trial`), `site`, `info` (incl. `k` and the templates `TPL`).

### Stage 2: response cache (`pool_resp_cache.m` → `resp_<M>_<ds>.mat`, `_hi.mat`)

6. **Window means per trial and channel** from `normMUA`: `Wlate` = 200–500 ms, `Wearly` = 40–100 ms, `Wbase` = −100–0 ms.
7. **Geometry table.** `stim` has one row per (array, fg, exact poses); `trialStim` gives each trial's row. `SNR_day` = the minimum over recording days of the normMUA file's SNR. Also stored: `stimMean`, 10-ms bins from −100 to 500 ms.

### Stage 3: observations per dataset (`sameobj_pool.m`, function `build_obs` → `sameobj/cache/obs_<M>_<ds>.mat`)

8. **Background trials.** For `comp_back100` and `comp_half`, keep only the city (or jungle) trials via ALLMAT col 8.
9. **Pair pictures.** Each fg = 2 geometry is paired with the fg = 1 geometry with identical poses. One pair = one *layout*.
10. **Put every RF in the true frame.**
    - **V1:** `c_true = kT * (Re(c/k) + i * sy * Im(c/k))`, `r_true = kT * r/k`, with `sy = +1` (N) or `−1` (F). `back_grid_half_NEW1` uses `grid_rf_frame.mat` instead.
    - **V4 and IT (THINGS maps):**
      - Fit a complex linear map `c_true = p1 * c_THINGS + p2` (scale + rotation + shift) from the THINGS V1 centres onto the true-frame V1 centres of this dataset.
      - Use V1 channels that have a valid THINGS fit (`all_test_corr ≥ 0.3` or NaN, `|c| < 1000` px, size > 0) and `SNR_day ≥ 2`.
      - Trim 5 times: refit with residual ≤ 2.5 x median.
      - Apply the fitted map to the V4/IT channels; radius = `|p1| * (szx + szy) / 4`.
      - Expected fit quality: r ≈ 0.95–0.99 for N, ≈ 1.00 for F.
11. **Decide which RFs are "on an animal".** Represent each RF as a disc of sample points (9 x 9 grid inside the unit circle, scaled by the radius). For each layout, test each site against both outlines:
    - **'strict' (V1, V4):** the RF centre is inside this animal and not the other, and no disc point is inside the other animal. Location = RF centre.
    - **'dominant' (IT, whose RFs are object-sized):** at least 25% of the disc points are on this animal only, and the share on the other animal only is at most a third of that. Location = centroid of the disc points on this animal.
12. **Compute the observation** (site x layout x animal under the RF):
    - `m = L(fg2) − L(fg1)` if the RF is on P, and `m = L(fg1) − L(fg2)` if it is on S. `L` = trial-averaged `Wlate` of that geometry.
    - So `m` is always *"this animal is the target" − "this animal is the distractor"*.
    - There is no baseline subtraction (the conditions are interleaved and use the same picture).
    - `mE` is the same thing for the early window, as a check (it should be ≈ 0).
13. **Map the location to the template frame** (`w = (loc − b)/a`, conjugated if mirrored) and store the animal class. Assert that all datasets of a pool use identical templates.
14. **Site quality,** two rules side by side:
    - **`day5` (main rule):** `SNR_day ≥ 5`.
    - **`lines`:** per site, the mean response over both attention conditions for (early, late) x (RF on crocodile, RF on monkey), each as `(resp − mean spont) / sd spont` over trials. Take the maximum of the four; it must exceed 0.7 (N) or 0.5 (F).
    - **Both rules:** drop sites whose spontaneous SD is more than 5 x the median of their area.

    - **`att` (attention rule, `sameobj_att_sites.m`):** the "significant" rule of the lines analyses
      (`core/decoding/attention_modulation_V1_3bin.m`, pTD < 0.05). Per channel and pool: two-sided Welch t-test over
      single trials, animal in the RF = target vs distractor, 200–500 ms, trials matched within each picture
      (weight min(nT, nD)), at least 20 matched trials. No SNR threshold; noisy sites dropped as in the other rules.
      Differences from the lines version: 200–500 instead of 300–500 ms, matched within picture instead of colour.
      This rule is circular for the size of the effect. `sameobj_att_heldout.m` selects on half of the trials and
      measures on the other half: the selected half is 1–13% larger than the held-out half.

### Stage 4: statistics (`sameobj_pool.m`, main script)

15. **Site means.** For each area x rule x (pooled or per dataset): every site's mean `m` over all its observations, then the mean over sites. Sites weigh equally, whatever their number of layouts.
16. **Hierarchical bootstrap,** 1000 repetitions:
    - Resample trials within each geometry, with one draw for all channels.
    - Recompute `L`.
    - Resample sites with replacement.
    - 95% CI = 2.5th–97.5th percentile.
17. **Pooled monkeys:** N+F = mean of the N and F estimates (and of their bootstrap replicates), so each monkey weighs 50%.

### Stage 5: maps

18. **Smoothed map in the template frame.**
    - Grid of 2 template units per pixel.
    - Gaussian kernel with one SD per area, set to half the measured RF size (`sameobj_rf_kernel.m`, `KFRAC = 0.5`, since 2026-12-23): 0.43 / 0.95 / 2.03 deg for V1 / V4 / IT, the same in every pool, dataset and figure.
    - RF-size SD = RF size (FWHM) / 2.355 = 0.86 / 1.90 / 4.06 deg; median over sites per monkey, then mean of N and F.
    - Maps drawn in the template frame (`sameobj_pool.m`, `sameobj_traces.m`) use the same width converted with one scale for all pools (median drawn size, 0.0346 deg per template unit): 12.5 / 27.5 / 58.7 template units.
    - Outputs end in `_rfk50`. `KFRAC = 1` gives the full RF size (`_rfk`), `KMODE = 'fixed'` the old hand-set kernel (15 / 15 / 25 template units, no suffix).
    - To redraw the `sameobj_maps` figures without the bootstrap: `REDRAW = true; sameobj_pool`.
    - `map = conv(sum of m) / conv(count)`; opacity = `min(1, conv(count)/8)`.
    - An animal's map is painted only inside its own outline.
19. **Coverage figure** (`sameobj_coverage.m`, mode `'coverage'`):
    - Each observation's RF disc goes template frame → example picture, clipped to the animal.
    - Value = number of *distinct sites* covering each pixel (N+F together).
    - % covered = share of the animal covered by ≥ 5 sites.
    - Example pictures are F bitmaps, accepted when their animal pixels match the geometry (IoU check).
20. **Late-modulation figure** (`sameobj_coverage.m`, mode `'modulation'`):
    - The map from step 18 is drawn in the example picture's frame, with the RF-based kernel in degrees (with `KMODE = 'fixed'`, the old kernel scaled by the animal's size in that example).
    - The example's target animal shows `+m` (green); the other animal shows `−m` (purple).
    - Where the animals overlap, the pixel belongs to the animal on top (the target).
    - N+F = the two monkey maps, averaged with each monkey's coverage as weight.
21. **Field figure with the background** (`sameobj_field.m`):
    - Adds background observations: RF centre on neither animal. For V1/V4 the RF disc must not reach the farther animal (it may overlap the nearer one); for IT at most 10% of the disc may be on the farther animal.
    - Value = nearer animal attended − not attended. It is placed in the nearer animal's template frame and signed + if that animal is the example's target, − otherwise.
    - Background observations that land on an example animal are dropped.
    - The kernel is applied per region (target / other animal / background), and each region's map is painted only inside that region.
    - The `.mat` output (table `F`) holds every observation in the example frame, with `dNear`/`dFar` = distance in degrees from the RF centre to the nearer/farther outline.

---

## 6. Main parameters

| Parameter | Value | Where |
|---|---|---|
| Late / early / baseline window | 200–500 / 40–100 / −100–0 ms | `pool_resp_cache.m` |
| Site rule (main) | `SNR_day ≥ 5`, not noisy (spont SD ≤ 5 x area median) | `sameobj_pool.m` |
| Lines rule | max SNR > 0.7 (N) / > 0.5 (F) | `sameobj_pool.m` |
| Attention rule (`SEL = 'att'`) | T vs D p < 0.05 two-sided, ≥ 20 matched trials | `sameobj_att_sites.m` |
| RF disc | 9 x 9 grid inside the unit circle | all |
| IT dominant rule | ≥ 25% of disc on own animal; other ≤ own/3 | `CFG.DOM_MIN`, `CFG.DOM_RATIO` |
| THINGS → V1 fit | test r ≥ 0.3, \|c\| < 1000, V1 SNR_day ≥ 2, 5 trims at 2.5 x median | `build_obs` |
| Map kernel SD | half the RF size: 0.43 / 0.95 / 2.03 deg (V1 / V4 / IT) | `KFRAC`, `sameobj_rf_kernel.m` |
| Minimum trials per condition per picture (field / noclip figures) | 5 (set it; default 0) | `MIN_TR` |
| Full opacity | 8 observations' kernel weight | `MIN_W` |
| Coverage threshold | ≥ 5 distinct sites | `MIN_SITES` |
| Background IT limit | ≤ 10% of disc on the farther animal | `IT_MAXF` |
| Bootstrap | 1000 (trials within geometry, then sites) | `NBOOT` |

---

## 7. Outputs

`results/dataset_pooling/`
- `cov_<M>_<ds>.mat`: per-trial geometry, V1 sites (stage 1)
- `resp_<M>_<ds>.mat`, `resp_<M>_<ds>_hi.mat`: window means and geometry means (stage 2)
- `grid_rf_frame.mat`: RF frame for `back_grid_half_NEW1`

`results/dataset_pooling/sameobj/`
- `cache/obs_<M>_<tag>.mat`: observations per dataset (`Dk.site`, `Dk.obs`, `Dk.L`, `Dk.E`, ...)
- `cache/bk_<M>_<ds>.mat`: background label per trial; `cache/tc_<M>_<ds>_bk<1|2>.mat`: time courses per background
- `sameobj_<pool>.mat`: `RES` (estimates, bootstrap, site counts), `OBS` (all observations), `COV`
- `sameobj_log*.txt`: the estimate tables (check these against section 8)
- `sameobj_maps_<pool>_<rule>.png`, `sameobj_summary_<pool>.png`: first-pass maps and estimates
- `sameobj_coverage_<pool>_day5.png/.pdf`, `sameobj_latemod_<pool>_day5.png/.pdf`: main figures
- `field/field_<pool>_<SEL>.png/.pdf/.mat`, `field/field_log_<SEL>.txt`: maps including the background
- `sameobj_traces_*`, `sameobj_frames_*`, `sameobj_movie_*.mp4`: time courses and movies

---

## 8. Reference numbers (to check a rerun)

Late (200–500 ms) target − distractor, normMUA, N+F, `SNR_day ≥ 5`, mean over sites:

| Pool | V1 | V4 | IT |
|---|---|---|---|
| grey | +0.044 [0.040 0.049], 251 sites | +0.109 [0.102 0.117], 184 | +0.075 [0.062 0.090], 73 |
| city | +0.030 [0.027 0.033], 418 | +0.084 [0.078 0.090], 217 | +0.061 [0.046 0.076], 67 |
| jungle | +0.034 [0.029 0.038], 311 | +0.091 [0.084 0.097], 193 | +0.051 [0.034 0.069], 63 |

The early window (40–100 ms) is within ±0.006 of 0 everywhere. Animal coverage (map opacity ≥ 0.5, N+F) is 84–100% per area and animal. Merged ≥ 5-site coverage: grey V1 94%, V4 and IT 100%; city 100% in all areas.

Background (from `field_<pool>_day5.mat`, nearer animal attended − not, N+F), by distance of the RF centre from the nearer outline:

| | on object | 0–0.5° | 0.5–1° | 1–2° | 2–3° |
|---|---|---|---|---|---|
| grey V1 | .044 | .040 | .033 | .027 | .012 |
| grey V4 | .109 | .106 | .102 | .086 | .056 |
| city V1 | .030 | .017 | .005 | .002 | −.002 |
| city V4 | .084 | .068 | .060 | .037 | .035 |

---

Site rules compared, N+F, target − distractor on the animals, 200–500 ms (sites):

| | attention p < 0.05 | lines SNR | SNR_day ≥ 5 |
|---|---|---|---|
| Grey V1 | .097 (561) | .079 (734) | .044 (251) |
| Grey V4 | .156 (281) | .151 (299) | .109 (184) |
| Grey IT | .226 (255) | .203 (253) | .075 (73) |
| City V1 | .044 (379) | .030 (752) | .030 (418) |
| City V4 | .090 (206) | .086 (295) | .084 (217) |
| City IT | .207 (217) | .147 (245) | .061 (67) |
| Jungle V1 | .054 (248) | .038 (532) | .034 (311) |
| Jungle V4 | .104 (196) | .095 (289) | .091 (193) |
| Jungle IT | .173 (182) | .122 (245) | .051 (63) |

## 9. Interpretation caveats (read before drawing conclusions)

1. **There is no neutral condition.** "Distractor suppression" (purple) is the
   same measure as "target enhancement" (green) with the sign flipped; it is not
   suppression relative to a baseline. Anything equally related to both animals
   cancels in target − distractor.
2. **The map is not data from the example picture.** Each pixel averages all
   layouts in which some RF fell on that body part, in any pose. A limb that
   overlaps the other animal in the example was usually clear of it in the
   source layouts. RFs that touch both animals are excluded (strict/dominant
   rules), partly because the target is drawn on top, so the pixels differ there.
3. **Sharp edges come from the masks.** Each animal's (or region's) map is
   smoothed separately and clipped to its outline.
4. **Background maps are relative to the nearer animal only.** The other
   animal sits in a different place in every source layout, so a point that is
   "between the animals" in the example was usually not between them in the data.
   For the question "does attention spread until the other object?", use
   analyses that classify each RF in its own layout (`bg_extent.m`,
   `nat_xsection.m`, `animals_gap.m`, `gap_paper_figure.m`).
5. **The 0–0.5° background bin is partly on the object.** The background rule
   only keeps the RF disc off the farther animal, so these RFs can overlap the
   nearer one.
6. **IT is thin in the grid sets** (N has 0–3 sites with `SNR_day ≥ 5` there),
   so merged IT maps lean on `comp_nat` and `comp_back100`.
7. **Start cues differ between datasets.** In the comp sets the start point is
   at either end of an animal (about 70/30); in `nat_9pos4` and the grid sets
   it is always the same end.
8. **V4/IT positions depend on the THINGS → V1 alignment** (step 10). Check the
   fit line in the log (r, median residual) for each dataset.

---

## 10. Rebuilding it in another language: minimal recipe

For each monkey and each dataset of a pool:

```
trials   = correct & intact & (background == wanted, if applicable)
geom     = unique rows of (array, fg, aP, bP, aS, bS, refl); L[ch, geom] = mean over trials of mean normMUA 200-500 ms
pairs    = (g2, g1): fg==2 and fg==1 geometries with identical poses
RF_V1    = kT * (x_file + i*sy*y_file), radius kT * r_file
RF_V4/IT = p1 * c_THINGS + p2   (p from a robust complex LS fit of THINGS V1 onto RF_V1)
for each pair, for each site, for each animal A in {P, S}:
    disc = RF centre + radius * unit-disc points
    keep if strict (V1/V4) or dominant (IT) rule holds for A
    m    = L[ch, A target] - L[ch, A distractor]
    w    = (location - b_A) / a_A   (conj if A is mirrored)
    store (site, dataset, area, class of A, w, m)
select sites (SNR_day >= 5, not noisy)
estimate = mean over sites of (mean m per site); N+F = (N + F)/2
CI       = bootstrap: trials within geometry (same draw for all channels), then sites
map      = Gaussian-kernel average of m over w, per animal class, clipped to the template outline
```
