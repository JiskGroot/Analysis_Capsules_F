# movie_en — attention movies coloured by elastic-net decoder weights (Nilson + Figaro lines, V1/V4/IT)

Run: `RUN_EN_MOVIES_N.m`. Outputs in `results/movie_en_N/`.
Nothing in `analyses/movie`, `analyses/decoding` or `core/` is changed.

## What it does

1. **Decoder = Pieter's in-sample elastic net** (`analyses/decoding/Attention_decoding_sparse_linear_V1_V4.m`):
   same trials (days 1–2, correct, ≥ 20 sites per quartet), sites (best SNR > 0.7), normalisation
   ((normMUA − spont) / response scale), quartet centring and site polarity (feature = response × role
   of the site in the +1 stimulus pair). Alpha 0.5; lambda = maximum in-sample accuracy on 300–500 ms
   (V1 1.4e-4, V4 2.6e-4, so essentially every site keeps a weight). **No cross-validation:
   training trials = test trials.**
2. **Time-resolved weights** (`en_movie_compute_N.m`): the same fit, at that fixed alpha/lambda,
   in every 10-ms bin from −200 to 500 ms → one weight vector per bin. Weights are standardised
   (β × SD of the feature). Per site, the weights are then averaged over 8 bins at a time
   (bins 1:8, 2:9, 3:10, …), so each frame shows an 80-ms window stepped by 10 ms.
   Checks: binned data reproduce Pieter's 300–500 ms features (max diff 1e-7), and refitting the
   late window reproduces his weights (r = 1.000).
3. **Movies** (`en_movie_render_N.m`): projection onto stim 38, K = 500 KNN pooling and colour
   scheme taken from the existing post-affine attention movies. Each point is a site × quartet
   at its growth-cone position. A positive weight (the site helps the read-out when it is on the
   target curve) is drawn on the target arm and a negative one on the distractor arm. Points are
   visible above the pre-stimulus p99.98 of the pooled values.
   `Value = 'td'` gives the same sites, windows and pooling with per-site T − D, for comparison.
   `Scale = 'old'` reaches white at 8× threshold, as the old movies do, and saturates late.
   `Scale = 'late'` reaches white at the late-window p95.
4. **Summary** (`en_movie_summary_N.m`): in-sample accuracy per bin, nonzero weights per bin,
   correlation between the weight map and the T − D map, and stills.

`Hyper = 'cv'` (alpha/lambda from `Attention_decoding_elastic_net_CV_V1_V4`, sparse lasso) is still
available (run with `Hyper = 'cv'` before `RUN_EN_MOVIES_N`; outputs tagged `_cv`).

## Caveats

- In-sample accuracy before stimulus onset is about 61–63% (overfitting with 137–190 predictors and
  about 1700–1800 trials). That level, not 50%, is the baseline.
- Because train = test and lambda is tiny, the weights are close to Σ⁻¹(μT − μD) of the same trials.
  That is why the weight map correlates with T − D even before stimulus onset. This correlation is
  partly built in and is not evidence of anything.
- `binned_normMUA_N_bin10_-200_500.mat` caches the binned single-trial data (about 0.4 GB).
- **The decoder-weight map cannot show a gradient along the curve.** Each site has one weight, but
  95–99% of the variation in a site's distance from the junction comes from it sitting at different
  places in different quartets (median range per site about 10 widths). Any near-to-far timing
  difference is therefore averaged out. The `td` comparison movie here pools per site and has the
  same problem. `en_gradient_N.m` measures the gradient on T − D per site × quartet instead.
  V1 onsets are about 165–195 ms near the junction and about 270 ms beyond 6 widths, roughly
  11–12 ms per width. V4 is weaker.

## Position-specific movies (2026-10-20)

- `Value = 'tdq'`: T − D of each site in each quartet, from `en_tdq_N.m`.
- `Value = 'contrib'`: the site's averaged raw weight × that T − D, i.e. its share of the decoder's
  target-minus-distractor score at that position. This version shows the junction-to-end spread.
- `en_window_scan_N.m` compares averaging windows from 10 to 160 ms. 60–80 ms keeps the full
  near-vs-far onset difference with much less noise than short windows. Windows of 120 ms or more
  start to shrink the difference.

## Figaro (RUN_EN_MOVIES_F.m; outputs in results/movie_en_F/)

All scripts take `'Monkey', 'F'` (V1, V4, IT); `en_paths.m` and `en_geometry.m` hold the per-monkey
file locations.

- **Input (`en_base_F.m`).** Pieter's in-sample elastic net, fitted on features built with the
  trial/site/role rules of `Attention_decoding_Figaro_capsules`: correct trials, best SNR > 0.5,
  valid d′, roles checked per quartet, 54 quartets. His Figaro script itself is a d′ template, not
  an elastic net. It would also load the 384-stimulus `Tall_*_lines_F` files in `data/data_mat`;
  the 216-stimulus files in `results/` are the right ones.
- **KNN smoothing.** Figaro has far fewer projected points, so K keeps the same fraction of points
  as the Nilson movie of that area: V1 74, V4 119, IT 50.

## Narrower sliding windows (2026-10-21)

`en_movie_render_N(..., 'MABins', L)` re-averages the stored per-bin weights, so no refit is
needed. `RUN_EN_MA_COMPARE.m` renders contribution movies with 2- and 4-bin (20/40-ms) windows for
both monkeys (files tagged `ma2`/`ma4`) and side-by-side stills (`contrib_window_compare_<M>.png`).
`en_ma_curves.m` plots near-junction vs far time courses per window length
(`results/movie_en_N/contrib_window_curves_NF.png`).

- **Timing:** the half-rise times and the near-to-far difference hardly change with window
  length. The windows are labelled by their centre, so symmetric averaging does not shift them.
- **Noise:** pre-stimulus noise roughly doubles at 40 ms and triples at 20 ms. The visibility
  threshold rises with it, from about 10% to 17% to 23% of the late colour maximum in Nilson V1,
  and from about 17% to 30% to 56% in Figaro V1.
- **Appearance:** an 80-ms frame centred at t already includes data up to t + 40 ms, so the far part
  lights up earlier in the frame sequence and the front looks smeared. At 40 ms the front moves
  visibly from frame to frame (Nilson V1/V4, Figaro V4) while staying readable. At 20 ms the frames
  get patchy, and Figaro V1 becomes too sparse.

## Nilson IT (2026-10-23)

Pieter's sparse-linear script covers V1/V4 only. `en_base_N_IT.m` builds IT (channels 769:1024)
with the same rules as his V4 proof: days 1–2, correct trials, best SNR > 0.7, valid d′ and
response scale, overlap excluded, roles reversed within each quartet, odd stimulus = +1, alpha 0.5,
lambda with the highest in-sample accuracy at 300–500 ms. The minimum number of sites per quartet is 1
(as for Figaro IT), not 20. It writes `results/movie_en_N/en_base_N.mat` (Pieter's V1/V4 copied
unchanged, plus IT), which `en_paths('N').baseFile` now points to, and extends the binned cache to all
1024 channels. `en_movie_compute_N` takes `'Areas'` and adds new areas to an existing
`en_timeresolved` file without refitting the others. `RUN_EN_MOVIES_N` and `RUN_EN_MA_COMPARE` skip
movies that already exist.

Nilson IT: 61 sites, 2198 trials, 96 quartets, lambda 0.0083, late-window in-sample accuracy 80.2%
(48 nonzero weights). Per 10-ms bin, accuracy is about 55% before stimulus onset and about 66% late.
K = 50, as in the old IT movies.

## Front speed vs window length, fixed weights (2026-12-02)

Question: the decoder movies seem to show the attention front spreading too slowly. Does the sliding window cause this?

- `en_front_speed.m` measures the front as the movie draws it. It uses the same KNN smoothing and threshold, sorts points by distance from the junction, and records when each distance band is visible (≥ 25% of its points above threshold) and when it reaches half-rise of its value. Output: `results/front_speed_<tag>_<M>.mat`.
- **The window length does not change the speed.** Across 10/20/40/80 ms the timing per distance band stays about the same in every area. Shorter windows are only noisier and sparser. 80 ms makes the far end visible earlier (smearing).
- **There is an onset artifact in `contrib`.** With per-bin in-sample weights, the junction region is visible from ~65–70 ms in Nilson V1 (~100 ms in Figaro V4), before T − D exists there (Nilson V1 near-junction T − D starts ~120–135 ms). This makes the front look as if it starts at visual onset and creeps.
- `en_balance_check.m` rules out colour imbalance (balanced and unbalanced T − D are identical; see `en_tdqbal_N.m`). It also rules out response-dependent noise (per-point SE is flat over time).
- **`Value = 'contribfix'`** uses the fixed late-window weight (`R.pieterLateCoefficient`) × windowed T − D. It is linear in T − D and has no onset artifact. The front starts when T − D starts: Nilson V1 ~120–140 ms, V4 ~120–140 ms, Figaro V4 ~160–180 ms. Nilson V4 and Figaro V4 then reach the far end by ~220 and ~300 ms. Nilson V1 is genuinely slow: about 12–13 ms per width, with the far end at ~300–360 ms, in line with `en_gradient_N`.
- Stills: `results/movie_en_N/front_strip_current_vs_fixed_N.png`, `results/movie_en_F/front_strip_current_vs_fixed_F_V4.png`.
