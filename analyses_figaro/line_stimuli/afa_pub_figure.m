%% afa_pub_figure.m
% Publication version of the population AFA plots of run_afa_batch_quantile.m
% (lines dataset, IT, direction-tuned units, both monkeys).
%
% Data preparation is identical to run_afa_batch_quantile.m (same unit selection,
% position-ranked groups, per-unit centring, and the same pooled CV seeds), so the
% profiles reproduce those plots. Differences:
%   * x axis in degrees of visual angle: pixel positions are divided by each
%     monkey's pixels per degree from the lines session logs (F 22.85, N 25.86;
%     until 2026-11-19 this used 38.05 / 44.82, which are screen widths in deg, not
%     px/deg). Figaro's stimuli were scaled by 38.05/44.82 = 0.849 px, so in degrees
%     F's geometry is 0.849 * 25.86 / 22.85 = 0.96 x N's: near-identical, units pooled.
%   * 95% confidence intervals: bootstrap over units, stratified by monkey
%     (resampling units within each monkey). For the CV subgroups the per-iteration
%     labels and test means of every unit are kept and the whole CV-averaged
%     profile is recomputed in every bootstrap sample.
%   * subgroup x positions are the mean positions of the units carrying that label
%     (averaged over CV iterations) instead of the positions of all units.
%
% Panels: a = schematic (an example image, to scale, with the target on the unit's
% preferred side or, same image, on the anti-preferred side; x = projection of the
% target-arm midpoint on the preferred axis through fixation); b = all units (F+N
% pooled); c = object-oriented units (separate regressions for preferred /
% anti-preferred arms win by AIC: a step at the boundary between the objects);
% d = attentional-field units (one regression across both arms wins: a smooth
% field over space).
%
% Outputs (<resultsDir>/attentional_field/pub/):
%   AFA_pub_FN.pdf/.svg/.png      exact 183 mm Nature page (input of afa_pub_layout.jsx)
%   AFA_pub_F.*, AFA_pub_N.*      same panels per monkey (supplementary)
%   AFA_pub_stats.txt             n, values and 95% CIs behind every point

%% Parameters (as run_afa_batch_quantile.m)
nGroups  = 4;
n_cv     = 100;
cv_train = 0.75;
x_deg    = 30;             % half-width of the direction window (set AFA_X_DEG before running to override)
if exist('AFA_X_DEG', 'var'), x_deg = AFA_X_DEG; end
timeBin  = 3;
nBoot    = 10000;           % population profile
nBootCV  = 2000;            % CV subgroup profiles
PPD      = struct('F', 22.85, 'N', 25.86);       % lines session logs (Par.PixPerDeg)
if exist('AFA_PPD', 'var'), PPD = AFA_PPD; end   % e.g. struct('F', 38.05, 'N', 44.82) reproduces the pre-2026-11-19 axes

pool = struct('projPref', {}, 'projAntip', {}, 'actPref_c', {}, 'actAntip_c', {}, ...
              'qGroupP', {}, 'qGroupA', {}, 'nKept', {}, 'monkey', {}, 'ppd', {}, 'prefDeg', {}, 'chan', {});
poolProjP = [];  poolActP = [];  poolProjA = [];  poolActA = [];  poolMk = [];

for iMonkey = 1:2
    if iMonkey == 1, monkeySuffix = 'F';  cfg = config_figaro();
    else,            monkeySuffix = 'N';  cfg = config();
    end
    ppd = PPD.(monkeySuffix);
    dirFile  = fullfile(cfg.matDir, sprintf('Attention_TargetSide_Tuning_IT_directiondelta_%s.mat', monkeySuffix));
    tallFile = fullfile(cfg.matDir, sprintf('Tall_IT_lines_%s.mat', monkeySuffix));
    BASE    = load(dirFile, 'OUT').OUT;
    FitLate = BASE.FitLate;
    RFrange = BASE.RFrange(:);
    nSites  = numel(RFrange);
    prefDeg_all = mod([FitLate.prefDeg].', 360);
    pLate   = [FitLate.pValueApprox].';
    r2Late  = [FitLate.r2TrainPct].';
    isDir   = isfinite(pLate) & (pLate < 0.05);
    TQ = sortrows(table((1:nSites).', r2Late, isDir, 'VariableNames', {'localIdx', 'r2', 'isSig'}), 'r2', 'descend');
    tunedRows = TQ(TQ.isSig, :);

    Stall = load(tallFile, 'ALLCOORDS', 'ALLTAB');
    ALLCOORDS = Stall.ALLCOORDS;
    stimNames = fieldnames(ALLCOORDS);
    [~, ordS] = sort(cellfun(@(f) sscanf(f, 'stim_%d'), stimNames));
    stimNames = stimNames(ordS);  nStim = numel(stimNames);
    t_fig = nan(nStim, 2);
    for k = 1:nStim
        sv = double(ALLCOORDS.(stimNames{k}).s(:))';
        t_fig(k, :) = 0.5 * (sv + double(ALLCOORDS.(stimNames{k}).t_fig(:))');
    end

    R3_full = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, sprintf('SNR_capsules_%s_d12.mat', monkeySuffix)), monkeySuffix, 'cfg', cfg);
    R3.meanAct   = R3_full.meanAct(RFrange, :, :);
    R3.meanSqAct = R3_full.meanSqAct(RFrange, :, :);
    if isvector(R3_full.nTrials), R3.nTrials = R3_full.nTrials(:);
    elseif ismatrix(R3_full.nTrials) && size(R3_full.nTrials, 1) >= max(RFrange), R3.nTrials = R3_full.nTrials(RFrange, :);
    else, R3.nTrials = R3_full.nTrials;
    end
    Tall_IT = load(tallFile, 'Tall_IT').Tall_IT;
    SNR = compute_snr_per_color_sites(R3, Tall_IT, (1:nSites).', 'Verbose', false);

    QT = BASE.QuartetTable;  nQuartets = height(QT);
    stimRef_q = double(QT.stimRef(:));  targetDir_q = double(QT.targetDirDeg(:));

    nTuned = height(tunedRows);
    uP = nan(nTuned, nGroups);  uAP = uP;  uA = uP;  uAA = uP;
    nValid = 0;
    for u = 1:nTuned
        iS = tunedRows.localIdx(u);
        prefD = prefDeg_all(iS);  u_pref = [cosd(prefD), sind(prefD)];
        muS = SNR.muSpont(iS);  sdS = SNR.sdSpont(iS);
        if ~(isfinite(muS) && isfinite(sdS) && sdS > 0), continue; end
        act = (double(squeeze(R3.meanAct(iS, :, timeBin))).' - muS) / sdS;
        projAlong = t_fig * u_pref.';
        nKept = 0;  [bPP, bPA, bAP, bAA] = deal(nan(nQuartets, 1));
        for q = 1:nQuartets
            angDiff = mod((targetDir_q(q) - prefD) + 180, 360) - 180;
            pairA = stimRef_q(q) + [0 4];  pairB = stimRef_q(q) + 1 + [0 4];
            if abs(angDiff) <= x_deg, prefPair = pairA; antipPair = pairB;
            elseif abs(angDiff) >= 180 - x_deg, prefPair = pairB; antipPair = pairA;
            else, continue
            end
            if any(prefPair > nStim) || any(antipPair > nStim), continue; end
            ap = mean(act(prefPair), 'omitnan');  aa = mean(act(antipPair), 'omitnan');
            if ~isfinite(ap) || ~isfinite(aa), continue; end
            nKept = nKept + 1;
            bPP(nKept) = mean(projAlong(prefPair));  bPA(nKept) = mean(projAlong(antipPair));
            bAP(nKept) = ap;  bAA(nKept) = aa;
        end
        if nKept < nGroups, continue; end
        bPP = bPP(1:nKept);  bPA = bPA(1:nKept);  bAP = bAP(1:nKept);  bAA = bAA(1:nKept);
        gm = mean([bAP; bAA], 'omitnan');  bAP = bAP - gm;  bAA = bAA - gm;
        grp = assign_pos_groups(nKept, nGroups);
        [~, sP] = sort(bPP);  [~, sA] = sort(bPA);
        qP = zeros(nKept, 1);  qA = qP;
        for g = 1:nGroups, qP(sP(grp{g})) = g;  qA(sA(grp{g})) = g; end
        nValid = nValid + 1;
        for g = 1:nGroups
            uP(nValid, g) = mean(bPP(qP == g)) / ppd;  uAP(nValid, g) = mean(bAP(qP == g));
            uA(nValid, g) = mean(bPA(qA == g)) / ppd;  uAA(nValid, g) = mean(bAA(qA == g));
        end
        pool(end + 1) = struct('projPref', bPP / ppd, 'projAntip', bPA / ppd, 'actPref_c', bAP, ...
            'actAntip_c', bAA, 'qGroupP', qP, 'qGroupA', qA, 'nKept', nKept, 'monkey', iMonkey, 'ppd', ppd, 'prefDeg', prefD, 'chan', RFrange(iS)); %#ok<SAGROW>
    end
    poolProjP = [poolProjP; uP(1:nValid, :)];  poolActP = [poolActP; uAP(1:nValid, :)]; %#ok<AGROW>
    poolProjA = [poolProjA; uA(1:nValid, :)];  poolActA = [poolActA; uAA(1:nValid, :)]; %#ok<AGROW>
    poolMk    = [poolMk; iMonkey * ones(nValid, 1)]; %#ok<AGROW>
    fprintf('Monkey %s: %d direction-tuned units with >= %d quartets\n', monkeySuffix, nValid, nGroups);
end
nU = numel(pool);
% Optional unit subset (set before running): AFA_KEEP = [monkey chan] rows to keep
% (monkey 1 = F, 2 = N), with AFA_TAG naming the output folder (pub_<AFA_TAG>).
if exist('AFA_KEEP', 'var') && ~isempty(AFA_KEEP)
    keep = ismember([[pool.monkey].' [pool.chan].'], AFA_KEEP, 'rows');
    pool = pool(keep);  poolProjP = poolProjP(keep, :);  poolActP = poolActP(keep, :);
    poolProjA = poolProjA(keep, :);  poolActA = poolActA(keep, :);  poolMk = poolMk(keep);
    nU = numel(pool);
    fprintf('Unit subset: %d units kept (F %d, N %d)\n', nU, nnz(poolMk == 1), nnz(poolMk == 2));
end

%% CV labels and test means per unit and iteration (same RNG stream as the pooled CV)
% AIC fits use pixel-free degrees: the label is invariant to rescaling x per unit.
Lab = false(nU, n_cv);  Inc = false(nU, n_cv);
TP = nan(nU, nGroups, n_cv);  TA = TP;
for iCV = 1:n_cv
    rng(iCV + 10000, 'twister');
    for u = 1:nU
        nK = pool(u).nKept;  nTr = round(cv_train * nK);  nTe = nK - nTr;
        if nTr < 4 || nTe < 1, continue; end
        idx = randperm(nK);  trI = idx(1:nTr);  teI = idx(nTr + 1:end);
        Lab(u, iCV) = aic_separate_better(pool(u).projPref(trI), pool(u).actPref_c(trI), ...
                                          pool(u).projAntip(trI), pool(u).actAntip_c(trI));
        Inc(u, iCV) = true;
        for g = 1:nGroups
            teP = teI(pool(u).qGroupP(teI) == g);  teA = teI(pool(u).qGroupA(teI) == g);
            if ~isempty(teP), TP(u, g, iCV) = mean(pool(u).actPref_c(teP)); end
            if ~isempty(teA), TA(u, g, iCV) = mean(pool(u).actAntip_c(teA)); end
        end
    end
end

%% Per-unit table (preferred direction, CV label fraction) for follow-up analyses
outDir = fullfile(cfg.resultsDir, 'attentional_field', 'pub');
if x_deg ~= 30, outDir = sprintf('%s_x%d', outDir, x_deg); end
if exist('AFA_TAG', 'var') && ~isempty(AFA_TAG), outDir = sprintf('%s_%s', outDir, AFA_TAG); end
if ~exist(outDir, 'dir'), mkdir(outDir); end
Units = table([pool.monkey].', [pool.chan].', [pool.prefDeg].', [pool.nKept].', sum(Lab & Inc, 2) ./ sum(Inc, 2), sum(Inc, 2), ...
    'VariableNames', {'monkey', 'chan', 'prefDeg', 'nKept', 'objFrac', 'nCV'});
save(fullfile(outDir, 'AFA_units.mat'), 'Units', 'Lab', 'Inc', 'x_deg', 'n_cv', 'cv_train', 'timeBin');
if exist('AFA_UNITS_ONLY', 'var') && AFA_UNITS_ONLY, fprintf('Saved %s\n', fullfile(outDir, 'AFA_units.mat')); return; end

%% Profiles and stratified unit-bootstrap CIs
rng(1, 'twister');
OUTS = struct();
for sName = {'FN', 'F', 'N'}
    s = sName{1};
    switch s, case 'FN', use = true(nU, 1); case 'F', use = poolMk == 1; otherwise, use = poolMk == 2; end
    Wb = boot_weights(poolMk(use), nBoot);  Wc = Wb(:, 1:nBootCV);
    % a: all units
    O.all = profile_ci(poolProjP(use, :), poolActP(use, :), poolProjA(use, :), poolActA(use, :), Wb);
    O.all.n = nnz(use);
    % b, c: CV subgroups
    for lab = {'obj', 'fld'}
        if strcmp(lab{1}, 'obj'), M = Lab(use, :) & Inc(use, :); else, M = ~Lab(use, :) & Inc(use, :); end
        O.(lab{1}) = cv_profile_ci(M, TP(use, :, :), TA(use, :, :), poolProjP(use, :), poolProjA(use, :), Wc);
    end
    O.nF = nnz(use & poolMk == 1);  O.nN = nnz(use & poolMk == 2);
    OUTS.(s) = O;
end

%% Figures
% panel a: example stimulus of monkey N (the last one loaded), stimulus 1 / its swapped partner 2
SCH = schematic_geometry(ALLCOORDS, Stall.ALLTAB, 1, PPD.N);
for sName = {'FN', 'F', 'N'}
    make_page(OUTS.(sName{1}), sName{1}, outDir, nGroups, x_deg, n_cv, SCH);
end
write_stats(OUTS, fullfile(outDir, 'AFA_pub_stats.txt'), nBoot, nBootCV, n_cv, x_deg);
save(fullfile(outDir, 'AFA_pub_data.mat'), 'OUTS', 'nGroups', 'n_cv', 'cv_train', 'x_deg', 'timeBin', 'PPD');
fprintf('All done: %s\n', outDir);

%% =====================================================================================
function grp = assign_pos_groups(nKept, nGroups)
base = floor(nKept / nGroups);  r = mod(nKept, nGroups);
grp = cell(nGroups, 1);  s = 1;
for g = 1:nGroups
    sz = base + (g > nGroups - r);
    grp{g} = (s:s + sz - 1).';  s = s + sz;
end
end

function label = aic_separate_better(xT, yT, xA, yA)
if numel(xT) < 2 || numel(xA) < 2, label = false; return; end
pT = polyfit(xT, yT, 1);  pA = polyfit(xA, yA, 1);  pC = polyfit([xT; xA], [yT; yA], 1);
RSS_sep = sum((yT - polyval(pT, xT)).^2) + sum((yA - polyval(pA, xA)).^2);
RSS_c   = sum(([yT; yA] - polyval(pC, [xT; xA])).^2);
if RSS_sep <= 0 || RSS_c <= 0, label = false; return; end
n = numel(xT) + numel(xA);
label = n * log(RSS_sep / n) + 8 < n * log(RSS_c / n) + 4;
end

function W = boot_weights(mk, B)
% Resampling counts (units x B), units resampled within each monkey.
n = numel(mk);  W = zeros(n, B);
for m = unique(mk)'
    idx = find(mk == m);  k = numel(idx);
    for b = 1:B, W(idx, b) = accumarray(randi(k, k, 1), 1, [k 1]); end
end
end

function P = profile_ci(xP, yP, xA, yA, W)
P.xP = mean(xP, 1, 'omitnan');  P.yP = mean(yP, 1, 'omitnan');
P.xA = mean(xA, 1, 'omitnan');  P.yA = mean(yA, 1, 'omitnan');
P.ciP = boot_mean_ci(yP, W);  P.ciA = boot_mean_ci(yA, W);
end

function ci = boot_mean_ci(Y, W)
% Y: units x groups; W: units x B resampling counts -> 2 x groups (2.5, 97.5 %)
G = size(Y, 2);  ci = nan(2, G);
for g = 1:G
    y = Y(:, g);  f = isfinite(y);  y(~f) = 0;
    m = (W' * y) ./ (W' * double(f));
    ci(:, g) = prctile(m, [2.5 97.5]);
end
end

function P = cv_profile_ci(M, TP, TA, xP, xA, W)
% Mean over CV iterations of the label-group mean of held-out activity.
[~, G, nI] = size(TP);
P.n = mean(sum(M, 1));
P.nRange = [min(sum(M, 1)) max(sum(M, 1))];
P.fracUnits = mean(M, 2);                         % how often each unit gets this label
w = mean(M, 2);  w = w / sum(w);                  % label-weighted x positions
P.xP = sum(xP .* w, 1, 'omitnan') ./ sum(isfinite(xP) .* w, 1);
P.xA = sum(xA .* w, 1, 'omitnan') ./ sum(isfinite(xA) .* w, 1);
[P.yP, P.ciP] = cv_boot(M, TP, W);
[P.yA, P.ciA] = cv_boot(M, TA, W);
end

function [y, ci] = cv_boot(M, T, W)
[nU, G, nI] = size(T);  B = size(W, 2);
y = nan(1, G);  ci = nan(2, G);
for g = 1:G
    X = reshape(T(:, g, :), nU, nI);
    F = M & isfinite(X);  X(~F) = 0;
    y(g) = mean(sum(X, 1) ./ sum(F, 1), 'omitnan');
    num = W' * X;  den = W' * double(F);          % B x nI
    mb = mean(num ./ den, 2, 'omitnan');          % B x 1
    ci(:, g) = prctile(mb, [2.5 97.5]);
end
end

function SCH = schematic_geometry(ALLCOORDS, ALLTAB, k, ppd)
% Example stimulus (degrees), rotated so that the target direction (distractor-arm
% end -> target-arm end) points right (= the unit's preferred direction) and
% mirrored vertically if needed so the arms point up. Rotation and mirroring
% about fixation leave the projection on the horizontal axis unchanged.
g = ALLCOORDS.(sprintf('stim_%d', k));
s = double(g.s(:)') / ppd;  f = double(g.t_fig(:)') / ppd;  b = double(g.t_back(:)') / ppd;
v = f - b;  th = atan2(v(2), v(1));
R = [cos(-th) -sin(-th); sin(-th) cos(-th)];
s = (R * s')';  f = (R * f')';  b = (R * b')';
if mean([f(2) b(2)]) < s(2), s(2) = -s(2); f(2) = -f(2); b(2) = -b(2); end
SCH.s = s;  SCH.armR = f;  SCH.armL = b;            % right arm = target in the preferred condition
SCH.w = double(ALLTAB(k, 7)) / ppd;
SCH.stim = k;
end

function make_page(O, setName, outDir, nGroups, x_deg, n_cv, SCH)
% 183 mm wide Nature page: a = schematic, b-d = profiles. Letters added in Illustrator.
C.pref = {[0.10 0.10 0.10], [47 111 181] / 255, [200 100 30] / 255};
C.anti = [140 140 140] / 255;
C.ref  = [200 200 200] / 255;
C.dist = [218 218 218] / 255;
W = 18.3;  H = 6.2;                                         % cm
f = figure('Units', 'centimeters', 'Position', [2 2 W H], 'Color', 'w', ...
    'PaperUnits', 'centimeters', 'PaperSize', [W H], 'PaperPosition', [0 0 W H], 'Renderer', 'painters');

% ---- a: schematic (two rows: preferred / anti-preferred) ----
draw_schematic(f, SCH, [0.35 3.15 4.1 2.45], true, C);
draw_schematic(f, SCH, [0.35 0.45 4.1 2.45], false, C);

% ---- b-d: profiles ----
left = [5.65 9.95 14.25];  wAx = 3.85;  bot = 0.95;  hAx = 4.45;
P = {O.all, O.obj, O.fld};
ttl = {'All units', 'Object-oriented units', 'Attentional-field units'};
nTxt = {sprintf('n = %d', O.all.n), sprintf('n \\approx %.0f', O.obj.n), sprintf('n \\approx %.0f', O.fld.n)};
allY = [];  allX = [];
for k = 1:3, allY = [allY, P{k}.ciP(:)', P{k}.ciA(:)']; allX = [allX, P{k}.xP, P{k}.xA]; end %#ok<AGROW>
yl = [floor(min(allY) * 20) / 20 - 0.05, ceil(max(allY) * 20) / 20 + 0.05];
xl = [floor(min(allX) * 2) / 2 - 0.25, ceil(max(allX) * 2) / 2 + 0.25];
xs = 1 + (diff(xl) > 9);                                    % 1 deg ticks, 2 deg when the range is wide
xt = xs * ceil(xl(1) / xs):xs:xl(2);
for k = 1:3
    ax = axes(f, 'Units', 'centimeters', 'Position', [left(k) bot wAx hAx]);  hold(ax, 'on');
    plot(ax, [0 0], yl, '-', 'Color', C.ref, 'LineWidth', 0.5);
    plot(ax, xl, [0 0], '-', 'Color', C.ref, 'LineWidth', 0.5);
    eb(ax, P{k}.xA, P{k}.yA, P{k}.ciA, C.anti, false);
    eb(ax, P{k}.xP, P{k}.yP, P{k}.ciP, C.pref{k}, true);
    xlim(ax, xl);  ylim(ax, yl);
    set(ax, 'FontName', 'Arial', 'FontSize', 6, 'TickDir', 'out', 'TickLength', [0.025 0.025], ...
        'LineWidth', 0.5, 'Box', 'off', 'XColor', 'k', 'YColor', 'k', 'Layer', 'top', 'XTick', xt, ...
        'YTick', ceil(yl(1) * 10 - 1e-9) / 10:0.1:yl(2) + 1e-9);   % 0.1 steps (auto ticks can drop to 0.05)
    ax.YAxis.TickLabelFormat = '%.1f';
    if k == 1
        ylabel(ax, 'IT activity (z, unit-centred)', 'FontSize', 7);
    else
        ax.YTickLabel = {};
    end
    if k == 2
        xlabel(ax, ['Target-arm position along preferred axis (' char(176) ')'], 'FontSize', 7);
    end
    title(ax, ttl{k}, 'FontSize', 7, 'FontWeight', 'bold');
    text(ax, 0.98, 0.03, nTxt{k}, 'Units', 'normalized', 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom', 'FontName', 'Arial', 'FontSize', 6, 'Color', [0.35 0.35 0.35]);
    pad = 0.03 * diff(yl);
    text(ax, xl(2), max(P{k}.ciP(2, :)) + pad, 'Preferred', 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom', 'FontName', 'Arial', 'FontSize', 6, 'Color', C.pref{k});
    text(ax, xl(1) + 0.04 * diff(xl), min(P{k}.ciA(1, :)) - pad, 'Anti-preferred', 'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'top', 'FontName', 'Arial', 'FontSize', 6, 'Color', [0.35 0.35 0.35]);
end
base = fullfile(outDir, ['AFA_pub_' setName]);
% print (not exportgraphics) keeps the exact 183 mm page for Illustrator
print(f, [base '.pdf'], '-dpdf', '-painters');
print(f, [base '.svg'], '-dsvg', '-painters');
print(f, [base '.png'], '-dpng', '-r600');
close(f);
fprintf('saved %s.pdf/.svg/.png\n', base);
end

function draw_schematic(f, SCH, pos, isPref, C)
% One row of panel a: the example image with the target on the preferred side
% (isPref) or the same image with target and distractor swapped.
ax = axes(f, 'Units', 'centimeters', 'Position', pos);  hold(ax, 'on');
axis(ax, 'off');  set(ax, 'Clipping', 'off');
if isPref
    tgt = SCH.armR;  dst = SCH.armL;  cT = C.pref{1};  lab = 'Preferred';  labC = C.pref{1};
else
    tgt = SCH.armL;  dst = SCH.armR;  cT = C.anti;  lab = 'Anti-preferred';  labC = [0.35 0.35 0.35];
end
% data window: equal aspect, stimulus height fills the row
ys = [SCH.s(2) SCH.armL(2) SCH.armR(2)];
yr = [min(ys) - 0.9 * SCH.w - 1.6, max(ys) + 0.9 * SCH.w + 1.5];   % top: room for the row title
xc = xr_center(SCH);
xr = mean(xc) + [-1 1] * diff(yr) * pos(3) / pos(4) / 2;
xlim(ax, xr);  ylim(ax, yr);  daspect(ax, [1 1 1]);
yAx = min(ys) - 0.9 * SCH.w - 0.8;                      % preferred axis drawn below the stimulus
% capsules: distractor first, target on top
[px, py] = capsule_xy(SCH.s, dst, SCH.w);  patch(ax, px, py, C.dist, 'EdgeColor', 'none');
[px, py] = capsule_xy(SCH.s, tgt, SCH.w);  patch(ax, px, py, cT, 'EdgeColor', 'none');
% fixation point
plot(ax, 0, 0, 's', 'MarkerSize', 2.5, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'none');
% preferred axis with arrow (unit's preferred direction = right)
xa = [xr(1) + 0.6, xr(2) - 0.4];
plot(ax, xa, [yAx yAx], '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.5);
patch(ax, xa(2) + [0 -0.55 -0.55], yAx + [0 0.22 -0.22], [0.45 0.45 0.45], 'EdgeColor', 'none');
plot(ax, [0 0], yAx + [-0.2 0.2], '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.5);   % fixation projection = 0
% target-arm midpoint and its projection (the x value of panels b-d)
m = (SCH.s + tgt) / 2;
plot(ax, [m(1) m(1)], [m(2) yAx], ':', 'Color', cT, 'LineWidth', 0.75);
plot(ax, m(1), m(2), 'o', 'MarkerSize', 2.5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', cT, 'LineWidth', 0.5);
plot(ax, m(1), yAx, 'o', 'MarkerSize', 3, 'MarkerFaceColor', cT, 'MarkerEdgeColor', cT);
% labels
text(ax, xr(1), yr(2), lab, 'FontName', 'Arial', 'FontSize', 6.5, 'FontWeight', 'bold', 'Color', labC, ...
    'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
% direct labels outside the far end of each arm
for arm = 1:2
    if arm == 1, e = tgt; s0 = 'target'; cc = cT; else, e = dst; s0 = 'distractor'; cc = [0.55 0.55 0.55]; end
    if e(1) > SCH.s(1), ha = 'left'; dx = 0.75 * SCH.w; else, ha = 'right'; dx = -0.75 * SCH.w; end
    text(ax, e(1) + dx, e(2), s0, 'FontName', 'Arial', 'FontSize', 5.5, 'Color', cc, ...
        'VerticalAlignment', 'middle', 'HorizontalAlignment', ha);
end
text(ax, xa(2), yAx - 0.35, 'pref. axis', 'FontName', 'Arial', 'FontSize', 5.5, 'Color', [0.35 0.35 0.35], ...
    'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
text(ax, m(1), yAx - 0.35, 'x', 'FontName', 'Arial', 'FontSize', 6, 'FontAngle', 'italic', 'Color', cT, ...
    'VerticalAlignment', 'top', 'HorizontalAlignment', 'center');
if ~isPref                                              % 4 deg scale bar, bottom row only (2 deg until the px/deg fix)
    yb = yr(1) + 0.15;
    plot(ax, xr(1) + 0.6 + [0 4], [yb yb], '-', 'Color', 'k', 'LineWidth', 0.75);
    text(ax, xr(1) + 4.85, yb, ['4' char(176)], 'FontName', 'Arial', 'FontSize', 5.5, ...
        'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
end
end

function c = xr_center(SCH)
c = [min([SCH.s(1) SCH.armL(1) SCH.armR(1) 0]), max([SCH.s(1) SCH.armL(1) SCH.armR(1) 0])];
end

function [x, y] = capsule_xy(p1, p2, w)
v = p2 - p1;  L = norm(v);  u = v / L;  n = [-u(2) u(1)];  r = w / 2;
a1 = atan2(n(2), n(1));  t = linspace(0, pi, 24);
c2 = p2 + r * [cos(a1 - t') sin(a1 - t')];             % cap around p2
c1 = p1 + r * [cos(a1 + pi - t') sin(a1 + pi - t')];   % cap around p1
P = [c2; c1];  x = P(:, 1);  y = P(:, 2);
end

function eb(ax, x, y, ci, col, filled)
v = isfinite(x) & isfinite(y);  x = x(v);  y = y(v);  ci = ci(:, v);
for i = 1:numel(x), plot(ax, [x(i) x(i)], ci(:, i), '-', 'Color', col, 'LineWidth', 0.75); end
plot(ax, x, y, '-', 'Color', col, 'LineWidth', 1);
if filled, fc = col; else, fc = 'w'; end
plot(ax, x, y, 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', fc, 'MarkerEdgeColor', col, 'LineWidth', 0.75);
end

function write_stats(OUTS, file, nBoot, nBootCV, n_cv, x_deg)
fid = fopen(file, 'w');
fprintf(fid, 'AFA publication figure - values behind every point\n');
fprintf(fid, 'Direction-tuned IT units (late window, P < 0.05), quartets with target direction within +/-%d deg of the preferred (or anti-preferred) direction, 4 position-ranked groups per arm per unit, activity centred per unit.\n', x_deg);
fprintf(fid, '95%% CI: percentile bootstrap over units, resampled within monkey (%d resamples; CV subgroups %d resamples, labels and held-out means of %d CV iterations kept per unit).\n\n', nBoot, nBootCV, n_cv);
names = {'all', 'All units'; 'obj', 'Object-oriented (separate fits win AIC)'; 'fld', 'Attentional field (combined fit wins AIC)'};
for s = {'FN', 'F', 'N'}
    O = OUTS.(s{1});
    fprintf(fid, '==== %s (F %d units, N %d units) ====\n', s{1}, O.nF, O.nN);
    for k = 1:3
        P = O.(names{k, 1});
        if k == 1, fprintf(fid, '%s: n = %d\n', names{k, 2}, P.n);
        else, fprintf(fid, '%s: mean n per CV iteration = %.1f (range %d-%d)\n', names{k, 2}, P.n, P.nRange(1), P.nRange(2)); end
        for arm = {'P', 'A'}
            x = P.(['x' arm{1}]);  y = P.(['y' arm{1}]);  ci = P.(['ci' arm{1}]);
            if arm{1} == 'P', an = 'preferred     '; else, an = 'anti-preferred'; end
            fprintf(fid, '  %s:', an);
            for g = 1:numel(x), fprintf(fid, '  x=%+.2f deg  %+.3f [%+.3f, %+.3f]', x(g), y(g), ci(1, g), ci(2, g)); end
            fprintf(fid, '\n');
        end
    end
    fprintf(fid, '\n');
end
fclose(fid);
end
