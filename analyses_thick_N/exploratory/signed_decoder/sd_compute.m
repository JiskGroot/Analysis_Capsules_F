% sd_compute.m
% Inputs for the signed (geometry-weighted) target/distractor decoder of the
% thick2 datasets. Set MONKEY = 'N' / 'F' before running (default 'N').
%
% Per stimulus and recording site, the RF centre is assigned to the target
% object (w = +1), the distractor object (w = -1) or neither (w = 0):
%   'strict' : RF centre inside the object mask (rf_table_target_distractor rule)
%   'margin' : RF centre within MARGIN_DEG of an object (nearest object wins)
% In both rules an RF is dropped (w = 0) when it lies within GAP_DEG of the
% other object (it would sample both) or within END_DEG of an arm end or the
% junction (cue dots / overlap).
%
% Every stimulus has an exact same-image partner (identical pixels; target and
% distractor swapped), stored in PAIR. The decoder centres each unit on the
% image mean so that only the attentional difference is left.
%
% Output: <resultsDir>/signed_decoder/sd_cache.mat

if ~exist('MONKEY', 'var'), MONKEY = 'N'; end
MONKEY = upper(MONKEY);
if MONKEY == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
outDir = fullfile(cfg.resultsDir, 'signed_decoder');
if ~exist(outDir, 'dir'), mkdir(outDir); end

BIN_MS     = 10;
EDGES      = -200:BIN_MS:500;
MARGIN_DEG = 0.5;
GAP_DEG    = 1.0;
END_DEG    = 0.5;
ppd        = cfg.pixPerDeg;

%% ---- Trial metadata -------------------------------------------------------------
m2   = matfile(fullfile(cfg.monkeyDir, cfg.trialsFile));
A    = m2.ALLMAT;
tbms = double(m2.tb);  tbms = tbms(:)';
okTr = A(:, 9) == 1;
nStim = max(A(:, 1));
meta = nan(nStim, size(A, 2));
for k = 1:nStim, meta(k, :) = A(find(A(:, 1) == k, 1), :); end
[~, ~, day] = unique(A(:, cfg.dayCol));

% width tiers: equal thirds of the sorted unique widths
uw = unique(meta(:, 7));
assert(mod(numel(uw), 3) == 0, 'Expected the number of widths to be divisible by 3.');
tier = ceil(3 * arrayfun(@(w) find(uw == w), meta(:, 7)) / numel(uw));

%% ---- Geometry, same-image partners ------------------------------------------------
Sg = load(fullfile(cfg.logsDir, cfg.tabFile), 'ALLCOORDS');  AC = Sg.ALLCOORDS;
G  = nan(nStim, 6);
for k = 1:nStim
    g = AC.(sprintf('stim_%d', k));
    G(k, :) = double([g.s(:)' g.t_fig(:)' g.t_back(:)']);
end
PAIR = nan(nStim, 1);
for k = 1:nStim
    j = find(vecnorm(G(:, 1:2) - G(k, 1:2), 2, 2) < 1 & vecnorm(G(:, 3:4) - G(k, 5:6), 2, 2) < 1 & ...
             vecnorm(G(:, 5:6) - G(k, 3:4), 2, 2) < 1 & meta(:, 7) == meta(k, 7) & meta(:, 8) ~= meta(k, 8));
    assert(numel(j) == 1, 'Stimulus %d: %d same-image partners.', k, numel(j));
    PAIR(k) = j;
end
img = min((1:nStim)', PAIR);                      % image id = lower stimulus number of the pair
fprintf('[%s] %d stimuli, %d images, %d widths, %d days\n', MONKEY, nStim, numel(unique(img)), numel(uw), max(day));

%% ---- RF assignment per stimulus ---------------------------------------------------
rf  = load(cfg.rfFile);
xrf = rf.all_centrex(:);  yrf = rf.all_centrey(:);
nCh = numel(xrf);
ALLTAB = zeros(nStim, 8);  ALLTAB(:, 7) = meta(:, 7);  ALLTAB(:, 8) = meta(:, 8);
Wstrict = zeros(nCh, nStim, 'int8');  Wmargin = zeros(nCh, nStim, 'int8');
dT = nan(nCh, nStim);  dD = nan(nCh, nStim);  alongFrac = nan(nCh, nStim);
for k = 1:nStim
    [~, masks, mi] = render_stim_with_masks2(AC, ALLTAB, k);
    W = mi.imageSize(1);  H = mi.imageSize(2);
    xp = round(xrf + W/2);  yp = round(H/2 - yrf);
    in = xp >= 1 & xp <= W & yp >= 1 & yp <= H & isfinite(xp);
    idx = nan(nCh, 1);  idx(in) = sub2ind([H W], yp(in), xp(in));
    bT = bwdist(masks.figArm);  bD = bwdist(masks.backArm);
    dT(in, k) = bT(idx(in));  dD(in, k) = bD(idx(in));
    % distance of the RF centre to the arm ends and junction (screen coords, px)
    P = [G(k, 1:2); G(k, 3:4); G(k, 5:6)];
    dEnd = min(pdist2([xrf yrf], P), [], 2);
    okRF = in & dEnd >= END_DEG * ppd;
    onT = dT(:, k) == 0;  onD = dD(:, k) == 0;
    Wstrict(okRF & onT & dD(:, k) >= GAP_DEG * ppd, k) = 1;
    Wstrict(okRF & onD & dT(:, k) >= GAP_DEG * ppd, k) = -1;
    nearT = dT(:, k) <= MARGIN_DEG * ppd & dD(:, k) >= GAP_DEG * ppd & dT(:, k) < dD(:, k);
    nearD = dD(:, k) <= MARGIN_DEG * ppd & dT(:, k) >= GAP_DEG * ppd & dD(:, k) < dT(:, k);
    Wmargin(okRF & nearT, k) = 1;
    Wmargin(okRF & nearD, k) = -1;
    % position along the arm (0 = junction, 1 = arm end), for later breakdowns
    for sg = [1 -1]
        if sg == 1, e = G(k, 3:4); else, e = G(k, 5:6); end
        v = e - G(k, 1:2);
        r = Wmargin(:, k) == sg;
        alongFrac(r, k) = (([xrf(r) yrf(r)] - G(k, 1:2)) * v') / (v * v');
    end
end
% the partner's assignment must be the exact mirror (same image, roles swapped)
assert(isequal(Wstrict(:, PAIR), -Wstrict), 'Strict assignment is not mirrored across image pairs.');
assert(isequal(Wmargin(:, PAIR), -Wmargin), 'Margin assignment is not mirrored across image pairs.');

areaNames = {'V1', 'V4', 'IT'};
areaCh    = {cfg.chanV1(:), cfg.chanV4(:), cfg.chanIT(:)};
chArea    = zeros(nCh, 1);
for ai = 1:3, chArea(areaCh{ai}) = ai; end
for ai = 1:3
    c = areaCh{ai};
    fprintf('[%s %s] units per object per stimulus (strict / margin), thin-med-thick: ', MONKEY, areaNames{ai});
    for t = 1:3
        fprintf(' %.1f/%.1f', mean(sum(Wstrict(c, tier == t) == 1, 1)), mean(sum(Wmargin(c, tier == t) == 1, 1)));
    end
    fprintf('\n');
end

%% ---- SNR (same definition as nature_fig: max over colour x early/late windows) ----
SNRch = nan(nCh, 1);
for ai = 1:3
    Sgeo = load(fullfile(cfg.matDir, sprintf('Tall_%s_thick_%s.mat', areaNames{ai}, MONKEY)));
    Tall = Sgeo.(['Tall_' areaNames{ai}]);
    if ai == 1, loadRows = cfg.chanV1(:); else, loadRows = Sgeo.RFrange(:); end
    assert(isequal(sort(loadRows), sort(areaCh{ai})), 'Tall rows do not match the %s channels.', areaNames{ai});
    S3 = load(fullfile(cfg.matDir, sprintf('SNR_capsules_%s_thick.mat', MONKEY)), 'R');
    R3 = S3.R;
    R3.meanAct = R3.meanAct(loadRows, :, :);  R3.meanSqAct = R3.meanSqAct(loadRows, :, :);
    if ismatrix(R3.nTrials) && size(R3.nTrials, 1) >= max(loadRows), R3.nTrials = R3.nTrials(loadRows, :); end
    sr = (1:numel(loadRows))';
    SN = compute_snr_per_color_sites(R3, Tall, sr, 'Verbose', false);
    SNRch(loadRows) = max([double(SN.yellowEarly(sr)), double(SN.yellowLate(sr)), ...
                           double(SN.purpleEarly(sr)), double(SN.purpleLate(sr))], [], 2, 'omitnan');
end

%% ---- Single trials, 10-ms bins (contiguous blocks of 32 channels) ------------------
m1  = matfile(fullfile(cfg.monkeyDir, cfg.normMUAFile));
tr  = find(okTr);
nB  = numel(EDGES) - 1;
binIdx = discretize(tbms, EDGES);
X   = zeros(nCh, numel(tr), nB, 'single');
tic;
for b = 0:(nCh / 32 - 1)
    rows = b*32 + (1:32);
    raw  = m1.normMUA(rows, :, :);
    raw  = raw(:, tr, :);
    for k = 1:nB, X(rows, :, k) = single(mean(raw(:, :, binIdx == k), 3)); end
end
fprintf('[%s] loaded/binned %d channels x %d trials in %.0f s\n', MONKEY, nCh, numel(tr), toc);
tC = (EDGES(1:end-1) + EDGES(2:end))' / 2;

TR = struct('stim', A(tr, 1), 'day', day(tr), 'row', tr);
save(fullfile(outDir, 'sd_cache.mat'), 'X', 'TR', 'tC', 'meta', 'tier', 'uw', 'PAIR', 'img', ...
    'Wstrict', 'Wmargin', 'dT', 'dD', 'alongFrac', 'SNRch', 'chArea', 'areaNames', 'xrf', 'yrf', ...
    'ppd', 'MONKEY', 'MARGIN_DEG', 'GAP_DEG', 'END_DEG', 'G', '-v7.3');
fprintf('[%s] saved %s\n', MONKEY, fullfile(outDir, 'sd_cache.mat'));
