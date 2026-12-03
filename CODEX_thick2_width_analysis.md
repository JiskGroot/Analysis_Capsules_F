# Codex brief: thick2 object-width analysis (monkeys N and F)

This brief tells a coding agent (Codex) how to reproduce the **thick2 object-width analysis** behind
`Fig_width_main`, in your own code structure. It lists the question, the data, every processing choice,
and the numbers your output should match.

Main claim: **attention reaches thin objects later than thick objects** (V1, V4, IT; clear in N, weaker in F).

Read `AGENTS.md` first. Its golden rules apply: do not change normalisation, SNR, windows, inclusion or
stats unless a step below says so.

---

## 0. Instructions for Codex

1. Work on a branch `codex/thick2-width`.
2. Reproduce the pipeline in §4 in the order given. You may restructure it (functions, folders), but keep
   every parameter in §5 unchanged.
3. Validate each stage against §6 before moving on. Tolerance: site and unit counts exact; onsets within
   about ±5 ms (bootstrap and permutation P values vary with the RNG).
4. Read existing code before writing new code. The reference implementation lives under
   `analyses_thick_N/exploratory/` (it handles **both** monkeys through a `MONKEY = 'N'/'F'` variable).
5. Do not commit `.mat` files or figures.
6. If a number does not match, stop and report the stage, the expected value and your value.
   Do not tune parameters to force a match.

---

## 1. Question and design

- **Task:** curve tracing with two capsule-shaped arms (one purple, one yellow-green) that share one end
  (the junction, where the cue dot is). The monkey traces the cued arm (attended object, T) and ignores the
  other arm (distractor, D). The dependent measure is attended − distractor (A − D) activity.
- **thick2 manipulation:** arm **width**. The arm length is fixed per stimulus family, so width changes the
  length-to-width ratio.
- **Width groups:** the unique widths (ALLMAT col 7, px) are sorted and split into **3 equal thirds**:
  thin, medium, thick (`tier = ceil(3 * rank / nWidths)`). nWidths must be divisible by 3 (assert this).
  The result is identical to ALLMAT col 3 (width multiplier 1/2/3) for every stimulus in both monkeys.
  See §2a for how to read this from ALLMAT.
  - N: 216 stimuli, 27 unique widths (9 per group), 36 images per width.
  - F: 72 stimuli = 3 V1 arrays × 3 width multipliers × 8 variants; 9 unique widths (3 per group);
    12 images per width.
  - Widths in degrees: N 0.63–0.93 / 1.26–1.85 / 1.88–2.78°; F 0.67–1.00 / 1.35–2.01 / 2.02–3.01°.
- **Same-image pairs:** every thick2 stimulus has an exact same-image partner (identical pixels) in which
  target and distractor are swapped (other arm cued). N 216/216 and F 72/72 stimuli have one. This lets
  the decoder remove all stimulus-driven activity (§5.3).
- **RF distance from the junction is matched across widths** (RFs sit at 35–65% of the arm, 100–250 px
  from the cue, in every width group). The width effect is therefore not a distance effect. It also means
  propagation *along* the arm cannot be tested with this dataset (see §7).

---

## 2. Data

| | Nilson (N) | Figaro (F) |
|---|---|---|
| normMUA | `data/Mr Nilson/ObjAtt_lines_normMUA_thick2.mat` | `data/Figaro/ObjAtt_lines_normMUA_thick2.mat` |
| trials (ALLMAT, tb) | `data/Mr Nilson/ObjAtt_lines_MUA_trials_thick2.mat` | `data/Figaro/ObjAtt_lines_MUA_trials_thick2.mat` |
| log with ALLCOORDS | `Extras/monkeyN/_logs/ObjAtt_lines_monkeyN_thick2_20220215_B1.mat` | `data/Figaro/ObjAtt_lines_monkeyF_thick2_20240410_B1.mat` |
| RF file | `data_mat_thick/THINGS_RF1s_N.mat` | `data_mat/THINGS_RF1s_F.mat` |
| config | `config_thick.m` | `config_thick_F.m` (standalone; does not call `config_figaro`) |
| V1 / V4 / IT channels | 1:512 / 513:768 / 769:1024 | 1:512 / **833:1024** / **513:832** |
| day column in ALLMAT | 11 | 10 |
| **px/deg** | **25.86** | **22.85** |
| results dir | `results_thick/` | `results_thick_F/` |

**normMUA** (Paolo's `norm_MUA.m`): per channel × day the mean −150..0 ms over all trials is subtracted
(one constant per channel × day, **not** per trial), then divided by the peak of the smoothed mean.

**RF coordinates:** `all_centrex`, `all_centrey` in px, screen-centred, y up. To index a stimulus image:
`xp = round(x + W/2)`, `yp = round(H/2 - y)`.

---

## 2a. Reading width (and everything else) from ALLMAT

`ALLMAT` is stored in the **trials file**, not the normMUA file. Load it with
`m = matfile(fullfile(cfg.monkeyDir, cfg.trialsFile)); A = m.ALLMAT;`. There is one row per trial, in the
same trial order as the 2nd dimension of `normMUA`. The time axis `tb` (ms) is in the same file.

Column values below were checked in both thick2 files on 2026-12-03.
N: 2146 trials × 11 columns. F: 1707 trials × 10 columns.

| Col | Meaning in thick2 | N values | F values |
|---|---|---|---|
| 1 | stimulus ID | 1–216 | 1–72 |
| 2 | array the stimulus was designed on | 1 2 3 4 5 8 9 10 101 (9, 10 = V4 blocks; 101 = none) | 2 5 7 (V1 arrays) |
| 3 | **width multiplier 1 / 2 / 3 = thin / medium / thick group** (not a cue distance in thick2) | 1 2 3 | 1 2 3 |
| 4 | attention code 1 / 2; flips between same-image partners. **Not used**: the T/D role of each site comes from geometry (§5.2) | 1 2 | 1 2 |
| 5 | cue vertex (stimuli 1–4 of a block of 8: cue at P1; 5–8: cue at P3) | 1 2 | 1 2 |
| 6 | angle (deg) | 24 unique | 8 unique |
| 7 | **arm width in px** | 27 unique, 16.2–71.8 | 9 unique, 15.4–68.9 |
| 8 | colour of the cued (target) object, 1 / 2 | 1 2 | 1 2 |
| 9 | correct (1) / error (−1) | 1, −1 (93.2% correct) | only 1 (file already holds only correct trials) |
| 10 | N: block within day; **F: day** | 1–5 | 1 2 |
| 11 | **N: day** | 1 2 3 | (absent) |

Widths in px per group (col 7 split by col 3):

| | thin (col 3 = 1) | medium (2) | thick (3) |
|---|---|---|---|
| N | 16.2 17.1 18.3 19.9 21.0 22.3 22.4 23.9 23.9 | 32.5 34.3 36.6 39.7 42.1 44.7 44.9 47.7 47.9 | 48.7 51.4 54.9 59.6 63.1 67.0 67.3 71.6 71.8 |
| F | 15.4 19.6 23.0 | 30.8 39.3 45.9 | 46.2 58.9 68.9 |

Width in degrees = px / px-per-deg (N 25.86, F 22.85).

The groups touch: F 45.9 (medium) vs 46.2 (thick); N 47.9 vs 48.7. Do **not** split widths with a px
threshold. Use the rank-thirds rule or col 3, and assert that they agree.

**Same-image partners in ALLMAT terms:** within every block of 4 consecutive stimulus IDs `[4g-3 : 4g]`, the
pairs are **(1,4) and (2,3)**, so `PAIR(1:8) = [4 3 2 1 8 7 6 5]` in **both** monkeys. Partners share
cols 2, 3, 5, 6 and 7 and differ in col 4 and col 8.

Reference code (as in `sd_compute.m`):

```matlab
m    = matfile(fullfile(cfg.monkeyDir, cfg.trialsFile));
A    = m.ALLMAT;   tb = double(m.tb);          % tb: time axis in ms
okTr = A(:, 9) == 1;                           % correct trials
nStim = max(A(:, 1));
meta = nan(nStim, size(A, 2));                 % one row per stimulus (col 7 is constant within a stimulus)
for k = 1:nStim, meta(k, :) = A(find(A(:, 1) == k, 1), :); end
uw   = unique(meta(:, 7));                     % unique widths (px)
assert(mod(numel(uw), 3) == 0);
tier = ceil(3 * arrayfun(@(w) find(uw == w), meta(:, 7)) / numel(uw));   % 1 thin, 2 medium, 3 thick
assert(isequal(tier, meta(:, 3)));             % holds in both monkeys
widthDeg = meta(:, 7) / cfg.pixPerDeg;
[~, ~, day] = unique(A(:, cfg.dayCol));        % day: col 11 (N) / col 10 (F)
trialTier = tier(A(:, 1));                     % width group of every trial
```

---

## 3. Known pitfalls (read before coding)

1. **px/deg.** Old code used 44.82 (N) / 38.05 (F). Those are full screen widths in degrees, not px/deg.
   The true session values are **25.86 (N)** and **22.85 (F)**, from `Par.PixPerDeg` in every thick2 log.
   All degree rules below (0.5° margin, 1° gap, 0.5° end) are in true degrees. The numbers in §6 are post-fix.
2. **Balanced units.** In thick2 (both monkeys) the balanced unit is the quartet `[4g-3 : 4g]`, with
   same-image pairs (1,4) and (2,3). The main lines dataset's quartets `[1 2 5 6]` / pairs `i ↔ i+4`
   are **wrong** for thick2 because they mix cue positions and confound colour. Safest: find pairs from
   geometry (§5.2) and check them against §2a.
3. **Recording day is unbalanced** for thin-width A vs D trials in both monkeys (N day 1: 146 vs 232
   trials; F: 100 vs 172). Response panels use day-balanced means (§5.4). In any cross-validation,
   never let a fold fall back to test trials (this caused leakage once).
4. **Selected RFs of a stimulus mostly lie on one object.** If you match unit counts, pool T and D units;
   per-side matching leaves K ≈ 2.
5. **Accuracy types differ.** 300–500 ms window accuracy (about 0.8–0.9) and per-10-ms-bin accuracy
   (about 0.66) are different quantities. Do not compare them directly.
6. **Hard-coded paths.** `width_resp_cache.m`, `width_main_figure.m` and `rebuild_width_ppd.m` hard-code
   `capsRoot`. Replace these with `cfg` paths in your version.

---

## 4. Pipeline (order of execution)

Run once per monkey (`MONKEY = 'N'`, then `'F'`) unless a step says otherwise.

| # | Step | Reference script | Output |
|---|---|---|---|
| 1 | RF tables per area (RF × stimulus geometry) | `analyses_thick_{N,F}/line_stimuli/Line_Stimuli.m` | `<matDir>/Tall_{V1,V4,IT}_thick_<M>.mat` (Tall, ALLCOORDS, ALLTAB, RFrange) |
| 2 | Per-stimulus mean responses and SNR inputs | `analyses_thick_{N,F}/line_stimuli/Analyse_Line_Stimuli.m` (+ `_V4`, `_IT`) | `SNR_capsules_<M>_thick.mat`, `Resp_capsules_<M>_thick.mat` |
| 3 | Day-balanced responses | `analyses_thick_N/exploratory/nature_fig/make_daybal_resp.m` | `Resp_capsules_<M>_thick_daybal.mat` |
| 4 | Single-trial cache: binning, RF roles, pairs, SNR | `analyses_thick_N/exploratory/signed_decoder/sd_compute.m` | `<resultsDir>/signed_decoder/sd_cache.mat` |
| 5 | **In-sample elastic-net decoder and onsets** | `analyses_thick_N/exploratory/elastic_net_decoder/en_insample.m` (+ `en_pieter_norm.m`) | `en_insample_N_snr0.7.mat`, `en_insample_F_snr0.1.mat` |
| 6 | V1 A/D response panels (both monkeys) | `analyses_thick_N/exploratory/main_width_figure/width_resp_cache.m` → `nature_fig/compute_tier_along.m` | `results_thick/main_width_figure/width_resp_cache.mat` |
| 7 | Figure and stats | `main_width_figure/width_main_figure.m` (+ `width_main_to_ai.jsx` for .ai) | `Fig_width_main.pdf/.png`, `Fig_width_main_stats.txt` |

Steps 4–7 together: `main_width_figure/rebuild_width_ppd.m`.
Core helpers: `core/render/render_stim_with_masks2.m`, `core/snr/compute_snr_per_color_sites.m`,
`core/decoding/avg_byStim.m`.
Pieter's original decoders, which this design adapts: `analyses/decoding/Attention_decoding_sparse_linear_V1_V4.m`
(in-sample λ choice) and `Attention_decoding_elastic_net_CV_V1_V4.m`.

---

## 5. Exact specification

### 5.1 Single-trial matrix (step 4)
- Correct trials only (`ALLMAT(:,9) == 1`).
- Bins: 10 ms, edges −200:10:500 ms, so bin centres run from −195 to 495 ms.
  Mean normMUA within each bin. X is channels × trials × bins.

### 5.2 Same-image partner and RF roles (step 4)
- Geometry per stimulus from ALLCOORDS: `s` (junction), `t_fig`, `t_back` (arm ends).
- Partner of stimulus k: the stimulus j with the same `s` (< 1 px), `t_fig(j) = t_back(k)` and
  `t_back(j) = t_fig(k)` (< 1 px), the same width and a different colour. Assert exactly one match.
  Image id = `min(k, PAIR(k))`.
- Render the masks with `render_stim_with_masks2` and compute the distance transforms to the target arm
  (dT) and the distractor arm (dD) at each RF centre.
- **'margin' rule (used throughout):**
  - Role w = +1 if dT ≤ 0.5° and dD ≥ 1° and dT < dD.
  - Role w = −1 if the same holds with T and D swapped.
  - Otherwise w = 0.
  - Also set w = 0 if the RF centre is within 0.5° of the junction or either arm end, or off-screen.
- Assert that the partner's roles are the exact negative: `W(:, PAIR) == -W`.

### 5.3 Decoder (step 5): in-sample elastic net, Pieter normalisation
- **SNR per channel** = max over {yellow, purple} × {early, late} of `compute_snr_per_color_sites`.
  Candidate units: area channels with SNR ≥ **0.7 (N)** / **0.1 (F)** and a nonzero role on at least one
  stimulus. An area needs ≥ 5 candidates.
- **Normalisation** (`en_pieter_norm.m`): x = (normMUA − muSpont) / (top − muSpont), where
  top = max(muYellowEarly, muYellowLate, muPurpleEarly, muPurpleLate).
  **No per-trial baseline and no day centring** (final choice).
- **Trials:** keep trials whose stimulus gives at least one candidate unit a nonzero role.
- **Image-pair centring:** per unit and bin, subtract the mean response to the image, i.e. the average of
  the two stimulus means of the pair, computed over all trials. Set NaN to 0.
- **Target-aligned features:** Z = w(unit, stim) × centred x (nU × nTr × nB).
  Zl = mean of Z over the 300–500 ms bins (`tC > 300 & tC < 500`).
- **Class:** c = +1 for the lower-numbered stimulus of each pair, −1 for the other. Fit on c × Zl.
- **Fit:**
  - `lassoglm(c .* Zl', c == 1, 'binomial', 'Alpha', 0.5, 'NumLambda', 60, 'LambdaRatio', 1e-4, 'Standardize', true, 'Weights', w)`
  - Weights balance the width × class cells (each cell gets equal total weight).
  - Drop the intercept.
- **λ choice:** highest in-sample accuracy of `Zl' * β > 0` (ties count 0.5). On ties, take the fewest
  nonzero weights, then the largest λ.
- **Read-out:** S(trial, bin) = Σ_u β_u Z_u. Divide by the SD of S over all trials × late bins.
  Positive values favour the attended object.
- **Per image:** mean output (imgMean) and accuracy (imgAcc) per image and bin. The width curve is the
  trial-weighted mean over the images of that width.
- **Decodable:** one-sided t-test of imgMean > 0 across images, P < 0.01 for ≥ 3 consecutive bins at t ≥ 0.
- **Onset t0 (main figure = 'free' fit):**
  - Fit y = b + a / (1 + exp(−(t − t0)/τ)) separately per width on the image-mean output, −100..500 ms.
  - b and a are solved linearly; t0 and log τ by `fminsearch`. Starts: t0 ∈ {150, 250, previous}, τ = 20 ms.
  - The fit is valid only if a > 0, 0 < t0 < 450 and 3 < τ < 150.
- **CI:** image bootstrap (1000 resamples within width). Report the 2.5–97.5 percentiles and the fraction
  of failed fits.
- **Thin vs thick P:** permute the width labels across thin + thick images (1000 permutations), refit, and
  compute P = (1 + #|null| ≥ |obs|) / (1 + nValid).
- **Seed:** `rng(20261016, 'twister')`.
- A 'shared'-slope variant (one τ for all widths) is also saved; it is **not** the main result.

### 5.4 V1 response panels (step 6)
- Use the day-balanced per-stimulus means (each recording day weighted equally).
- Per-site rescaling: same as §5.3 (peak normalisation), no extra baseline.
- RF margin 0.5°, ≥ 1° from the other arm (`MIN_GAP_PX = round(ppd)`), junction overlap excluded.
  The site must have stimulus pairs at **all three widths**, so the same sites enter every width.
- **Site selection:**
  - SNR ≥ 0.7 (N) / 0.1 (F).
  - Attention-modulated: one-sided A > D at 300–500 ms, P < 0.2. The test is trial-level, colour-balanced
    and pooled over widths, so it cannot favour a width.
  - Result: **N 166 sites, F 26 sites.**
- **Onset:** first bin of a cluster-based permutation test across sites (A > D, cluster P < 0.01,
  ≥ 30 ms, peak effect ≥ 0.02).
- **Plot smoothing:** 30 ms for A/D traces, 20 ms for A − D. Tests run on unsmoothed bins.
- Reference parameter struct: `width_resp_cache.m` (P and SEL).

---

## 6. Expected results (validation targets; post px/deg fix, generated 2026-11-19)

**Decoder** (in-sample elastic net, free logistic t0, image bootstrap 95% CI, width-label permutation P):

| M | Area | units nonzero / cand. | t0 thin / med / thick (ms) | thin − thick [CI] | P | window acc thin / med / thick |
|---|---|---|---|---|---|---|
| N | V1 | 168 / 170 | 240 / 183 / 176 | +64 [10, 101] | 0.001 | .84 / .88 / .92 |
| N | V4 | 117 / 119 | 233 / 152 / 138 | +96 [62, 140] | 0.001 | .87 / .89 / .94 |
| N | IT | 54 / 54 | 184 / 159 / 159 | +24 [−13, 70] | 0.19 | .86 / .92 / .95 |
| F | V1 | 75 / 107 | 327 / 288 / 221 | +106 [20, 220] | 0.16 | .69 / .77 / .80 |
| F | V4 | 46 / 47 | 263 / 229 / 174 | +89 [−16, 177] | 0.047 | .74 / .70 / .83 |
| F | IT | 92 / 106 | 256 / 225 / 191 | +65 [−17, 130] | 0.069 | .78 / .83 / .88 |

- Images per width: N 36, F 12.
- Trials thin / medium / thick: N 581 / 722 / 697; F 557 / 574 / 576.
- Thin bootstrap fit failures: F V1 0.29, F V4 0.21, F IT 0.33; all others ≤ 0.03.

**V1 responses** (cluster onset of A > D, ms; late 300–500 ms A − D with t across sites):

| M | sites | onset thin / med / thick | late A − D thin / med / thick |
|---|---|---|---|
| N | 166 | 175 / 145 / 105 | 0.143 (16.6) / 0.189 (29.8) / 0.278 (30.1) |
| F | 26 | 385 / 255 / 225 | 0.162 (5.3) / 0.265 (8.4) / 0.254 (8.6) |

- F V1 thin has a pre-stimulus A − D offset (+0.126, t = 3.5), so read the F thin onset as conservative.

**Reading:**
- N: thin is later in V1 and V4 with every variant tried. N IT is not robust.
- F: all estimates are positive, but significance depends on the onset model. The F V1 result is fragile:
  with the baseline fixed at 0, the thin-later effect disappears.

---

## 7. Decisions already made (do not redo unless asked)

- **In-sample, not cross-validated, decoder.** Onset is the quantity of interest, and one decoder is shared
  across widths. Window accuracies are therefore optimistic and are not reported as decoding performance.
  A CV variant exists (`en_cv_accuracy.m`, `en_decode.m`) but is not used.
- **Pieter normalisation** rather than per-trial baseline + day centring. Pieter normalisation gives higher
  accuracy, and the N width effects are unchanged.
- **No extra baseline correction.** Per-stimulus baselines (10–24 trials) mainly add noise.
  Variants are kept as `*_sbase.mat` / `*_base*.mat` for Extended Data.
- **Free logistic per width** (baseline, amplitude, t0, τ all free). A shared τ mixes "later" with "slower":
  N thin τ ≈ 50–60 ms vs ≈ 30 ms for thick.
- **Figure panels:** d/h show in-sample % correct; onsets and decodable bars come from the continuous output.
- **Excluded from this figure:** behaviour (accuracy vs width: N 82/99/99%, F 65/88/93%) and the
  growth-cone distance model.
- **Not testable with thick2:** width × position along the arm. RFs cover only 35–65% of the arm, and
  growth-cone distance ranges never overlap between thin and thick (`coverage_along.m`).

**Robustness / Extended Data candidates** (code exists in `elastic_net_decoder/`):
- `en_onset_alt.m`: four onset measures. Pre-px/deg-fix; needs a rerun.
- `en_onset_base0.m`: baseline fixed at 0. Needs a rerun.
- `en_tune.m`: F grid over SNR, margin, window, α.
- `en_explore.m`: score variants.
- `signed_decoder/`: an earlier diagonal-LDA version with in-fold T − D unit selection, giving the same
  thin-later pattern in N.

---

## 8. Minimal acceptance checklist

- [ ] Width groups: N 27 widths → 3 × 9; F 9 widths → 3 × 3. Group equals ALLMAT col 3. Images per width: N 36, F 12.
- [ ] Each stimulus has exactly one same-image partner, and RF roles are mirrored across the pair.
- [ ] Candidate unit counts match §6 (N V1 170, V4 119, IT 54; F V1 107, V4 47, IT 106).
- [ ] Free-fit t0 per width within ±5 ms of §6; the thin − thick sign matches in all six monkey × area cells.
- [ ] V1 response sites: N 166, F 26; cluster onsets match §6.
- [ ] Pre-stimulus decoder output |z| ≤ 1 at the image level in every monkey × area × width.
