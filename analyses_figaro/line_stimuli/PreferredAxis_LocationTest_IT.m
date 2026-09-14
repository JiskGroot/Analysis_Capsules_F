function OUT = PreferredAxis_LocationTest_IT(Puser)
% PREFERREDAXIS_LOCATIONTEST_IT
% Test whether IT neurons with a significant preferred target direction are
% driven by object-based tuning or by an attentional field on the visual field.
%
% The midline between the two capsule legs divides the stimulus into target
% side and distractor side.  For each IT site, the optimal target direction
% is the direction orthogonal to this midline (pointing from distractor side
% to target side) that maximises the target-minus-distractor (T-D) response.
% This preferred direction is taken from Attention_TargetSide_Tuning_IT
% (FitLate), which fits the T-D contrast as a function of the direction of
% the vector distractor-tip → target-tip (= the arrow direction perpendicular
% to the midline).
%
% Two hypotheses are tested for each significantly tuned site:
%
%   Object-based model:
%     The T-D response is highest when the current stimulus's target
%     direction aligns with the unit's preferred target direction,
%     REGARDLESS of where the configuration sits on the visual field.
%     Predictor: objAlignProj = cos(theta_quartet - theta_pref)
%
%   Attention-field model:
%     The T-D response is highest when the configuration is physically
%     placed such that the target side is further toward the preferred
%     direction on the visual field.
%     Predictor: posProjOnPref = pairMid · pref_direction
%     (midpoint between distractor and target tips, projected onto the
%      preferred direction — the centre of the configuration on screen,
%      independent of orientation)
%
% Primary test: partial Spearman r(posProjOnPref, deltaResponse | objAlignProj)
%   Significant positive r  → Attention-field model
%   Near-zero / non-significant r → Object-based model
%
% Within-alignment-window test (P.useAlignmentWindow = true):
%   Restricts each site's quartets to those where the target direction falls
%   within P.alignmentWindowDeg degrees of the unit's preferred direction.
%   Within this window object alignment is approximately constant, so a
%   direct Spearman r(posProjOnPref, deltaResponse) tests the screen-position
%   effect without the partial-correlation confound.
%
% PREREQUISITES: Run Attention_TargetSide_Tuning_IT with P.Monkey = 1 (or 2)
% first, so that the cached .mat file exists.

%% Settings
P = struct();
P.Monkey      = 1;
P.sigAlpha    = 0.05;
P.posAlpha    = 0.05;
P.minQuartets = 15;
% Within-alignment-window analysis
P.useAlignmentWindow = false;   % set true to enable the window test
P.alignmentWindowDeg = 45;      % half-width around theta_pref (degrees)
P.minQuartetsWindow  = 8;       % minimum in-window quartets required
P.makeSummaryFigures = true;
P.makeExampleFigures = true;
P.nExampleSites = 3;
% T-D response field figure
P.makeResponseFieldFigure = false;  % set true to enable
P.responseFieldSites      = [];     % global electrode indices to plot (e.g. [956 929 937])
P.responseFieldSigma      = 50;     % Gaussian kernel sigma (screen coordinate units)
P.capsuleHalfLength       = 150;    % half-length from midpoint to capsule tip (screen coords)
P.responseFieldXlim       = [-960 960];  % screen X bounds (1920px centred at 0)
P.responseFieldYlim       = [-540 540];  % screen Y bounds (1080px centred at 0)
P.responseFieldAutoN      = 0;      % when >0, auto-selects this many direction-tuned sites
P.saveResult  = true;

if nargin >= 1 && ~isempty(Puser)
    fn = fieldnames(Puser);
    for i = 1:numel(fn)
        P.(fn{i}) = Puser.(fn{i});
    end
end

assert(exist('partialcorr', 'file') == 2, ...
    'PreferredAxis_LocationTest_IT requires partialcorr (Statistics Toolbox).');
assert(exist('ranksum', 'file') == 2, ...
    'PreferredAxis_LocationTest_IT requires ranksum (Statistics Toolbox).');
assert(exist('signrank', 'file') == 2, ...
    'PreferredAxis_LocationTest_IT requires signrank (Statistics Toolbox).');

cfg = config_figaro();

%% Monkey-specific paths
if P.Monkey == 1
    monkeySuffix = "N";
    targetFile = 'Attention_TargetSide_Tuning_IT_directiondelta_N.mat';
elseif P.Monkey == 2
    monkeySuffix = "F";
    targetFile = 'Attention_TargetSide_Tuning_IT_directiondelta_F.mat';
else
    error('PreferredAxis_LocationTest_IT:InvalidMonkey', ...
        'P.Monkey must be 1 (Nilson) or 2 (Figaro).');
end

targetPath = fullfile(cfg.matDir, targetFile);
outPath = fullfile(cfg.matDir, ...
    sprintf('PreferredAxis_LocationTest_IT_%s.mat', char(monkeySuffix)));

assert(exist(targetPath, 'file') == 2, ...
    ['Missing %s.\nRun Attention_TargetSide_Tuning_IT with P.Monkey = %d first.'], ...
    targetPath, P.Monkey);

%% Load Attention_TargetSide_Tuning_IT results
fprintf('Loading Attention_TargetSide_Tuning_IT results from %s\n', targetPath);
Sta = load(targetPath, 'OUT');
assert(isfield(Sta, 'OUT') && isstruct(Sta.OUT), '%s must contain struct OUT.', targetFile);
A = Sta.OUT;

QuartetTable = A.QuartetTable;
% thetaDeg: direction from distractor tip to target tip (= arrow perpendicular to midline)
thetaDeg     = double(QuartetTable.targetDirDeg(:));
% midX/midY: midpoint between the two capsule tips = centre of the configuration on screen
midX         = double(QuartetTable.pairMidX(:));
midY         = double(QuartetTable.pairMidY(:));
% deltaLate: T-D response contrast (target window minus distractor window), normalised by spont. SD
deltaLate    = A.deltaQuartetLate;
% Fit: preferred target direction per site
Fit          = A.FitLate;
isTuned      = logical(A.isDirectionTunedLate(:));
RFrange      = A.RFrange(:);
nSites       = numel(RFrange);

fprintf('Loaded: %d IT sites, %d quartets, monkey %s\n', ...
    nSites, numel(thetaDeg), char(monkeySuffix));
fprintf('Object-based / Attention-field test — direction-tuned sites (late, p<%.2f): %d\n', ...
    P.sigAlpha, nnz(isTuned));
if P.useAlignmentWindow
    fprintf('Within-alignment-window test ENABLED: window = +/-%.0f deg, min quartets = %d\n', ...
        P.alignmentWindowDeg, P.minQuartetsWindow);
end

%% Per-site location tests
fprintf('\nComputing per-site partial-correlation tests...\n');
Res = run_location_test(deltaLate, thetaDeg, midX, midY, Fit, isTuned, RFrange, P);

%% Population report
fprintf('\n=== Object-based vs. Attention-field test (monkey %s) ===\n', char(monkeySuffix));
print_population_report(Res, P);

%% Figures
if P.makeSummaryFigures
    make_summary_figure(Res, monkeySuffix, P);
end
if P.makeExampleFigures && any(isfinite(Res.partialR))
    make_example_figure(Res, deltaLate, thetaDeg, midX, midY, Fit, ...
        sprintf('Tuned sites (%s)', char(monkeySuffix)), P);
end
if P.makeResponseFieldFigure && (~isempty(P.responseFieldSites) || P.responseFieldAutoN > 0)
    make_response_field_figure(Res, deltaLate, thetaDeg, midX, midY, monkeySuffix, P);
end

%% Pack and save output
OUT.P            = P;
OUT.monkeySuffix = monkeySuffix;
OUT.RFrange      = RFrange;
OUT.Res          = Res;

if P.saveResult
    save(outPath, 'OUT', '-v7.3');
    fprintf('\nSaved to %s\n', outPath);
end
end

% =========================================================================
function Res = run_location_test(deltaLate, thetaDeg, midX, midY, ...
    FitStruct, isTunedMask, RFrange, P)
% For each tuned site, compute:
%   objAlignProj  = cos(theta_quartet - theta_pref)
%                   How well the current stimulus's target direction aligns
%                   with the unit's preferred target direction.
%                   This is the Object-based model predictor.
%
%   posProjOnPref = pairMid · pref_direction
%                   How far the configuration midpoint is toward the
%                   preferred direction on screen.
%                   This is the Attention-field model predictor.
%
% Primary: partial Spearman r(posProjOnPref, deltaLate | objAlignProj)
% Window:  direct Spearman r restricted to quartets within
%          P.alignmentWindowDeg of theta_pref

tunedIdx = find(isTunedMask(:));
nT = numel(tunedIdx);

Res.siteIdx     = nan(nT, 1);
Res.globalSite  = nan(nT, 1);
Res.prefDeg     = nan(nT, 1);
Res.arrowEffect = nan(nT, 1);
Res.nQuartets   = nan(nT, 1);
Res.partialR    = nan(nT, 1);
Res.partialP    = nan(nT, 1);
Res.rankSumP    = nan(nT, 1);
Res.medianDiff  = nan(nT, 1);
% Within-alignment-window fields (filled only when P.useAlignmentWindow)
Res.withinR        = nan(nT, 1);
Res.withinP        = nan(nT, 1);
Res.withinN        = nan(nT, 1);
Res.withinMedAlign = nan(nT, 1);

for k = 1:nT
    iSite   = tunedIdx(k);
    prefDeg = FitStruct(iSite).prefDeg;
    y       = deltaLate(iSite, :).';

    % Object-based model predictor: alignment of target direction with preferred
    objAlignProj = cosd(thetaDeg - prefDeg);

    % Attention-field model predictor: centre of configuration toward preferred side
    posProjOnPref = midX .* cosd(prefDeg) + midY .* sind(prefDeg);

    valid = isfinite(y) & isfinite(objAlignProj) & isfinite(posProjOnPref);

    Res.siteIdx(k)     = iSite;
    Res.globalSite(k)  = RFrange(iSite);
    Res.prefDeg(k)     = prefDeg;
    Res.arrowEffect(k) = FitStruct(iSite).effectRangeObs;
    Res.nQuartets(k)   = nnz(valid);

    % --- Primary test: full partial correlation ---
    if nnz(valid) >= P.minQuartets
        yv  = y(valid);
        ov  = objAlignProj(valid);
        pv  = posProjOnPref(valid);

        try
            [r, p] = partialcorr(pv, yv, ov, 'type', 'Spearman');
            Res.partialR(k) = r;
            Res.partialP(k) = p;
        catch
        end

        posGroup = yv(pv > 0);
        negGroup = yv(pv < 0);
        if numel(posGroup) >= 3 && numel(negGroup) >= 3
            try
                Res.rankSumP(k)   = ranksum(posGroup, negGroup);
                Res.medianDiff(k) = median(posGroup) - median(negGroup);
            catch
            end
        end
    end

    % --- Within-alignment-window test ---
    if P.useAlignmentWindow
        % Angular difference modulo 360, mapped to [-180, 180]
        angDiff  = mod(thetaDeg - prefDeg + 180, 360) - 180;
        inWindow = abs(angDiff) <= P.alignmentWindowDeg;
        validW   = isfinite(y) & isfinite(posProjOnPref) & inWindow;

        Res.withinN(k)        = nnz(validW);
        Res.withinMedAlign(k) = median(objAlignProj(validW));

        if nnz(validW) >= P.minQuartetsWindow
            try
                [rW, pW] = corr(posProjOnPref(validW), y(validW), 'type', 'Spearman');
                Res.withinR(k) = rW;
                Res.withinP(k) = pW;
            catch
            end
        end
    end
end
end

% =========================================================================
function print_population_report(Res, P)
pr = Res.partialR;
pp = Res.partialP;
ok = isfinite(pr);
n  = nnz(ok);

fprintf('Object-based vs. Attention-field: %d / %d tuned sites had >= %d quartets to test\n', ...
    n, numel(pr), P.minQuartets);
if n < 3
    fprintf('Too few sites for population test.\n');
else
    [p_pop, ~, stats_pop] = signrank(pr(ok), 0, 'tail', 'both');
    fprintf('Population Wilcoxon sign-rank on partial r: p = %.4g | signed-rank = %.0f\n', ...
        p_pop, stats_pop.signedrank);
    fprintf('Partial r — median = %.4f | mean = %.4f | range [%.3f, %.3f]\n', ...
        median(pr(ok)), mean(pr(ok)), min(pr(ok)), max(pr(ok)));

    nSigPos = nnz(isfinite(pp) & pp < P.posAlpha & pr > 0);
    nSigNeg = nnz(isfinite(pp) & pp < P.posAlpha & pr < 0);
    fprintf(['Per-site significant attention-field effect (p<%.2f): ' ...
        '%d positive, %d negative (of %d tested)\n'], ...
        P.posAlpha, nSigPos, nSigNeg, n);

    if p_pop >= P.posAlpha
        fprintf('--> Result: consistent with OBJECT-BASED MODEL (population partial r not different from 0)\n');
    elseif median(pr(ok)) > 0
        fprintf('--> Result: consistent with ATTENTION-FIELD MODEL (partial r shifted positive, p=%.4g)\n', p_pop);
    else
        fprintf('--> Result: partial r shifted negative (p=%.4g) — unexpected direction\n', p_pop);
    end
end

% Within-alignment-window report
if P.useAlignmentWindow
    wr = Res.withinR;
    okW = isfinite(wr);
    nW  = nnz(okW);
    fprintf('\n--- Within-alignment-window (±%.0f deg, min %d quartets) ---\n', ...
        P.alignmentWindowDeg, P.minQuartetsWindow);
    fprintf('Sites with sufficient in-window quartets: %d / %d\n', nW, numel(wr));
    if nW >= 3
        [p_win, ~, stats_win] = signrank(wr(okW), 0, 'tail', 'both');
        fprintf('Spearman r — median = %.4f | mean = %.4f | sign-rank p = %.4g\n', ...
            median(wr(okW)), mean(wr(okW)), p_win);
        nSigWpos = nnz(isfinite(Res.withinP) & Res.withinP < P.posAlpha & wr > 0);
        nSigWneg = nnz(isfinite(Res.withinP) & Res.withinP < P.posAlpha & wr < 0);
        fprintf('Per-site significant (p<%.2f): %d positive, %d negative\n', ...
            P.posAlpha, nSigWpos, nSigWneg);
        if p_win >= P.posAlpha
            fprintf('--> Within-window: consistent with OBJECT-BASED MODEL\n');
        elseif median(wr(okW)) > 0
            fprintf('--> Within-window: consistent with ATTENTION-FIELD MODEL\n');
        else
            fprintf('--> Within-window: negative shift — anti-attention-field\n');
        end
        fprintf('Median in-window object alignment: %.3f (should be near 1)\n', ...
            median(Res.withinMedAlign(okW), 'omitnan'));
    else
        fprintf('Too few sites for population test.\n');
    end
end
end

% =========================================================================
function make_summary_figure(Res, monkeySuffix, P)
nCols = 2 + double(P.useAlignmentWindow);
fig = figure('Color', 'w', ...
    'Name', sprintf('Object-based vs Attention-field test (%s)', char(monkeySuffix)), ...
    'NumberTitle', 'off');
useTiled = exist('tiledlayout', 'file') == 2;
if useTiled
    tl = tiledlayout(fig, 1, nCols, 'TileSpacing', 'compact', 'Padding', 'compact');
end

if useTiled, ax1 = nexttile(tl); else, ax1 = subplot(1,nCols,1); end
plot_partial_r_hist(ax1, Res, P, ...
    sprintf('Full partial r (%s)', char(monkeySuffix)));

if useTiled, ax2 = nexttile(tl); else, ax2 = subplot(1,nCols,2); end
plot_effect_vs_position(ax2, Res, P, ...
    'Target-direction effect vs. attention-field partial r');

if P.useAlignmentWindow
    if useTiled, ax3 = nexttile(tl); else, ax3 = subplot(1,nCols,3); end
    plot_within_r_hist(ax3, Res, P, ...
        sprintf('Within \\pm%.0f\\circ of \\theta_{pref} (%s)', ...
        P.alignmentWindowDeg, char(monkeySuffix)));
end

if exist('sgtitle', 'file') == 2
    sgtitle(fig, sprintf('Object-based vs. Attention-field model — monkey %s', char(monkeySuffix)));
end
end

% =========================================================================
function plot_partial_r_hist(ax, Res, P, ttl)
pr = Res.partialR;
ok = isfinite(pr);
n  = nnz(ok);

if n == 0
    title(ax, [ttl, ' (no data)']);
    return;
end

histogram(ax, pr(ok), 15, 'FaceColor', [0.30 0.55 0.82], 'EdgeColor', 'none');
hold(ax, 'on');
xline(ax, 0, 'k--', 'LineWidth', 1.5);

if n >= 3
    [p_pop, ~, ~] = signrank(pr(ok), 0, 'tail', 'both');
    nSig = nnz(isfinite(Res.partialP) & Res.partialP < P.posAlpha);
    med = median(pr(ok));
    if p_pop >= P.posAlpha
        modelLabel = 'Object-based model';
    elseif med > 0
        modelLabel = 'Attention-field model';
    else
        modelLabel = 'Negative shift (anti-attention-field)';
    end
    titleStr = sprintf('%s\nn=%d | pop. p=%.3g | median r=%.3f | sig.=%d/%d\n%s', ...
        ttl, n, p_pop, med, nSig, n, modelLabel);
else
    titleStr = sprintf('%s (n=%d, insufficient)', ttl, n);
end

xlabel(ax, 'Partial Spearman r (screen position | object alignment)');
ylabel(ax, 'N sites');
title(ax, titleStr, 'FontSize', 9);
grid(ax, 'on');
end

% =========================================================================
function plot_within_r_hist(ax, Res, P, ttl)
wr = Res.withinR;
ok = isfinite(wr);
n  = nnz(ok);

if n == 0
    title(ax, [ttl, ' (no data)']);
    return;
end

histogram(ax, wr(ok), 15, 'FaceColor', [0.85 0.45 0.15], 'EdgeColor', 'none');
hold(ax, 'on');
xline(ax, 0, 'k--', 'LineWidth', 1.5);

if n >= 3
    [p_pop, ~, ~] = signrank(wr(ok), 0, 'tail', 'both');
    nSig = nnz(isfinite(Res.withinP) & Res.withinP < P.posAlpha);
    med  = median(wr(ok));
    if p_pop >= P.posAlpha
        modelLabel = 'Object-based model';
    elseif med > 0
        modelLabel = 'Attention-field model';
    else
        modelLabel = 'Negative shift (anti-attention-field)';
    end
    titleStr = sprintf('%s\nn=%d | pop. p=%.3g | median r=%.3f | sig.=%d/%d\n%s', ...
        ttl, n, p_pop, med, nSig, n, modelLabel);
else
    titleStr = sprintf('%s (n=%d, insufficient)', ttl, n);
end

xlabel(ax, sprintf('Spearman r (position | within \\pm%.0f\\circ of \\theta_{pref})', ...
    P.alignmentWindowDeg));
ylabel(ax, 'N sites');
title(ax, titleStr, 'FontSize', 9);
grid(ax, 'on');
end

% =========================================================================
function plot_effect_vs_position(ax, Res, P, ttl)
ok = isfinite(Res.partialR) & isfinite(Res.arrowEffect);
if ~any(ok)
    title(ax, ttl);
    return;
end
scatter(ax, Res.arrowEffect(ok), Res.partialR(ok), 30, [0.30 0.55 0.82], ...
    'filled', 'MarkerFaceAlpha', 0.65);
hold(ax, 'on');
% Overlay within-window r in orange when enabled
if P.useAlignmentWindow
    okW = isfinite(Res.withinR) & isfinite(Res.arrowEffect);
    if any(okW)
        scatter(ax, Res.arrowEffect(okW), Res.withinR(okW), 30, [0.85 0.45 0.15], ...
            'filled', 'MarkerFaceAlpha', 0.65);
        legend(ax, 'Full partial r', 'Within-window r', 'Location', 'best');
    end
end
yline(ax, 0, 'k--', 'LineWidth', 1.2);
xlabel(ax, 'Target-direction effect range (spont. SD)');
ylabel(ax, 'Attention-field r');
title(ax, ttl, 'FontSize', 9);
grid(ax, 'on');
end

% =========================================================================
function make_example_figure(Res, deltaLate, thetaDeg, midX, midY, ...
    FitStruct, figName, P)
% When useAlignmentWindow is true, select sites by largest |withinR|,
% otherwise by largest |partialR|.
if P.useAlignmentWindow && any(isfinite(Res.withinR))
    rVec = Res.withinR;
else
    rVec = Res.partialR;
end
ok  = isfinite(rVec) & isfinite(Res.partialR);
if ~any(ok)
    return;
end
[~, ord] = sort(abs(rVec(ok)), 'descend');
okIdx    = find(ok);
n_show   = min(P.nExampleSites, numel(ord));
siteSel  = Res.siteIdx(okIdx(ord(1:n_show)));

fig = figure('Name', figName, 'NumberTitle', 'off', 'Color', 'w');
useTiled = exist('tiledlayout', 'file') == 2;
if useTiled
    tl = tiledlayout(fig, 1, n_show, 'TileSpacing', 'compact', 'Padding', 'compact');
end

axHandles = gobjects(n_show, 1);
for i = 1:n_show
    iSite   = siteSel(i);
    prefDeg = FitStruct(iSite).prefDeg;

    y             = deltaLate(iSite, :).';
    objAlignProj  = cosd(thetaDeg - prefDeg);
    posProjOnPref = midX .* cosd(prefDeg) + midY .* sind(prefDeg);
    valid = isfinite(y) & isfinite(objAlignProj) & isfinite(posProjOnPref);

    resIdx = find(Res.siteIdx == iSite, 1);
    pR = Res.partialR(resIdx);
    pP = Res.partialP(resIdx);

    if useTiled
        ax = nexttile(tl);
    else
        ax = subplot(1, n_show, i);
    end
    axHandles(i) = ax;
    hold(ax, 'on');

    if P.useAlignmentWindow
        % Angular distance from preferred direction
        angDiff  = mod(thetaDeg - prefDeg + 180, 360) - 180;
        inWindow = abs(angDiff) <= P.alignmentWindowDeg & valid;
        outWin   = ~inWindow & valid;

        % Off-window quartets: small gray
        if any(outWin)
            scatter(ax, posProjOnPref(outWin), y(outWin), 18, [0.75 0.75 0.75], ...
                'filled', 'MarkerFaceAlpha', 0.4);
        end
        % In-window quartets: coloured by alignment
        if any(inWindow)
            scatter(ax, posProjOnPref(inWindow), y(inWindow), 40, ...
                objAlignProj(inWindow), 'filled');
            colormap(ax, redblue_local());
            caxis(ax, [-1 1]);
            % Regression on in-window only
            pvW = posProjOnPref(inWindow);
            yvW = y(inWindow);
            if numel(pvW) >= 3
                pf = polyfit(pvW, yvW, 1);
                xg = linspace(min(pvW), max(pvW), 100);
                plot(ax, xg, polyval(pf, xg), '-', 'Color', [0.85 0.45 0.15], 'LineWidth', 2);
            end
        end
        % Title shows both full partial r and within-window r
        wR = Res.withinR(resIdx);
        wP = Res.withinP(resIdx);
        wN = Res.withinN(resIdx);
        title(ax, {sprintf('Site %d | \\theta_{pref}=%.0f%s', ...
                           Res.globalSite(resIdx), prefDeg, char(176)), ...
                   sprintf('r_{partial}=%.3f  p=%.3g', pR, pP), ...
                   sprintf('r_{win}=%.3f  p=%.3g  n=%d', wR, wP, wN)}, ...
            'FontSize', 9);
    else
        yv = y(valid);
        pv = posProjOnPref(valid);
        av = objAlignProj(valid);

        scatter(ax, pv, yv, 36, av, 'filled');
        colormap(ax, redblue_local());
        caxis(ax, [-1 1]);
        if numel(pv) >= 3
            p_fit = polyfit(pv, yv, 1);
            xg    = linspace(min(pv), max(pv), 100);
            plot(ax, xg, polyval(p_fit, xg), 'k-', 'LineWidth', 1.5);
        end
        title(ax, {sprintf('Site %d | \\theta_{pref}=%.0f%s', ...
                           Res.globalSite(resIdx), prefDeg, char(176)), ...
                   sprintf('r_{partial}=%.3f  p=%.3g', pR, pP), ...
                   sprintf('\\Deltamedian=%.3f', Res.medianDiff(resIdx))}, 'FontSize', 9);
    end

    xlabel(ax, 'Midpoint position → preferred direction (a.u.)');
    if i == 1
        ylabel(ax, 'T-D response (spont. SD)');
    end
    grid(ax, 'on');
end

% Shared colorbar
cb = colorbar(axHandles(end));
cb.Label.String = 'Object alignment: cos(\theta_{target} - \theta_{pref})';

if exist('sgtitle', 'file') == 2
    sgtitle(figName);
end
end

% =========================================================================
function make_response_field_figure(Res, deltaLate, thetaDeg, midX, midY, monkeySuffix, P)
% Dipole T-D response field for each requested IT site.
%
% For each quartet, the T-D response (deltaLate) is spread as a dipole:
%   +deltaLate Gaussian at t_fig  = target tip  (pairMid + halfLen * dir)
%   -deltaLate Gaussian at t_back = distractor tip (pairMid - halfLen * dir)
%
% The resulting map has a positive lobe where the target arm appeared
% and a negative lobe where the distractor arm appeared, so the preferred
% target direction reads out as a positive->negative gradient.
%
% Parameters:
%   P.responseFieldSites  — global electrode indices (can be empty)
%   P.responseFieldAutoN  — when >0, auto-selects this many sites
%   P.responseFieldSigma  — Gaussian kernel sigma (screen coordinate units)
%   P.capsuleHalfLength   — half-length from midpoint to capsule tip
%   P.responseFieldXlim   — [xMin xMax] screen bounds
%   P.responseFieldYlim   — [yMin yMax] screen bounds

halfLen = P.capsuleHalfLength;
sigma   = P.responseFieldSigma;
sigma2  = sigma^2;

validQ  = isfinite(midX) & isfinite(midY) & isfinite(thetaDeg);

% Reconstruct target and distractor tip positions from midpoint + direction
figX = midX + halfLen * cosd(thetaDeg);   % target tip
figY = midY + halfLen * sind(thetaDeg);
bakX = midX - halfLen * cosd(thetaDeg);   % distractor tip
bakY = midY - halfLen * sind(thetaDeg);

% Grid bounds: use screen limits if provided, else auto from tip positions
if ~isempty(P.responseFieldXlim)
    xMin = P.responseFieldXlim(1);  xMax = P.responseFieldXlim(2);
else
    allX = [figX(validQ); bakX(validQ)];
    pad  = 3 * sigma;
    xMin = min(allX) - pad;  xMax = max(allX) + pad;
end
if ~isempty(P.responseFieldYlim)
    yMin = P.responseFieldYlim(1);  yMax = P.responseFieldYlim(2);
else
    allY = [figY(validQ); bakY(validQ)];
    pad  = 3 * sigma;
    yMin = min(allY) - pad;  yMax = max(allY) + pad;
end

nPts  = 150;
xGrid = linspace(xMin, xMax, nPts);
yGrid = linspace(yMin, yMax, nPts);
[XX, YY] = meshgrid(xGrid, yGrid);

% Pre-compute per-quartet Gaussians at both tip positions (shared across sites)
qIdx   = find(validQ);
nVQ    = numel(qIdx);
G_fig  = zeros(nPts, nPts, nVQ);
G_back = zeros(nPts, nPts, nVQ);
for qi = 1:nVQ
    q = qIdx(qi);
    G_fig(:,:,qi)  = exp(-((XX - figX(q)).^2  + (YY - figY(q)).^2)  / (2*sigma2));
    G_back(:,:,qi) = exp(-((XX - bakX(q)).^2  + (YY - bakY(q)).^2)  / (2*sigma2));
end
% Coverage denominator: sum of all kernel weights at each pixel
weightMap = sum(G_fig, 3) + sum(G_back, 3);
covered   = weightMap > 1e-4 * max(weightMap(:));

% Determine which sites to plot
sitesToPlot = P.responseFieldSites(:)';
if isempty(sitesToPlot) && isfield(P, 'responseFieldAutoN') && P.responseFieldAutoN > 0
    nAuto = P.responseFieldAutoN;
    okW   = isfinite(Res.withinR);
    if any(okW)
        % Pick sites evenly spread across the within-R distribution
        [~, sortOrd] = sort(Res.withinR(okW));
        okIdx    = find(okW);
        pickPos  = round(linspace(1, numel(sortOrd), min(nAuto, numel(sortOrd))));
        sitesToPlot = Res.globalSite(okIdx(sortOrd(pickPos)))';
    else
        okP = isfinite(Res.partialR);
        [~, sortOrd] = sort(Res.partialR(okP), 'descend');
        okIdx = find(okP);
        sitesToPlot = Res.globalSite(okIdx(sortOrd(1:min(nAuto, numel(sortOrd)))))';
    end
end

if isempty(sitesToPlot)
    fprintf('make_response_field_figure: no sites to plot.\n');
    return;
end

nS    = numel(sitesToPlot);
nCols = min(nS, 4);
nRows = ceil(nS / nCols);

fig = figure('Name', sprintf('T-D dipole response field (%s)', char(monkeySuffix)), ...
    'Color', 'w', 'NumberTitle', 'off');
useTiled = exist('tiledlayout', 'file') == 2;
if useTiled
    tl = tiledlayout(fig, nRows, nCols, 'TileSpacing', 'compact', 'Padding', 'compact');
end

for i = 1:nS
    globalIdx = sitesToPlot(i);
    resRow    = find(Res.globalSite == globalIdx, 1);

    if isempty(resRow)
        fprintf('Site %d not found in direction-tuned sites — skipping.\n', globalIdx);
        continue;
    end

    iSite   = Res.siteIdx(resRow);
    prefDeg = Res.prefDeg(resRow);
    tdResp  = deltaLate(iSite, :).';

    % Dipole accumulation: +tdResp at target tip, -tdResp at distractor tip
    sumMap = zeros(nPts, nPts);
    for qi = 1:nVQ
        q = qIdx(qi);
        if ~isfinite(tdResp(q)); continue; end
        sumMap = sumMap + tdResp(q) * G_fig(:,:,qi) - tdResp(q) * G_back(:,:,qi);
    end

    % Weighted-mean T-D response at each covered pixel
    avgMap = nan(nPts, nPts);
    avgMap(covered) = sumMap(covered) ./ weightMap(covered);

    if useTiled, ax = nexttile(tl); else, ax = subplot(nRows, nCols, i); end
    imagesc(ax, xGrid, yGrid, avgMap);
    set(ax, 'YDir', 'normal');
    hold(ax, 'on');

    colormap(ax, redblue_local());
    finiteVals = avgMap(covered & isfinite(avgMap));
    if ~isempty(finiteVals)
        clim_val = max(abs(finiteVals));
        if isfinite(clim_val) && clim_val > 0
            caxis(ax, [-clim_val, clim_val]);
        end
    end
    cb = colorbar(ax);
    cb.Label.String = 'T-D response (spont. SD)';

    % Small dots at stimulus midpoints
    scatter(ax, midX(validQ), midY(validQ), 6, 'k', 'o', ...
        'LineWidth', 0.3, 'MarkerEdgeAlpha', 0.15);

    % Preferred-direction arrow centred on stimulus cloud
    cx = mean(midX(validQ));
    cy = mean(midY(validQ));
    arrowLen = (xMax - xMin) * 0.12;
    quiver(ax, cx, cy, arrowLen*cosd(prefDeg), arrowLen*sind(prefDeg), 0, ...
        'k', 'LineWidth', 2.5, 'MaxHeadSize', 0.6);

    pR = Res.partialR(resRow);
    wR = Res.withinR(resRow);
    title(ax, {sprintf('Site %d  \\theta_{pref}=%.0f%s', globalIdx, prefDeg, char(176)), ...
               sprintf('r_{partial}=%.3f  r_{win}=%.3f', pR, wR)}, 'FontSize', 9);
    xlabel(ax, 'Screen X (px)');
    if mod(i-1, nCols) == 0; ylabel(ax, 'Screen Y (px)'); end
    xlim(ax, [xMin xMax]);
    ylim(ax, [yMin yMax]);
    grid(ax, 'off');
end

if exist('sgtitle', 'file') == 2
    sgtitle(fig, sprintf('Dipole T-D response field — %s  (\\sigma=%.0f, halfLen=%.0f)', ...
        char(monkeySuffix), sigma, halfLen));
end
end

% =========================================================================
function cmap = redblue_local()
n = 64;
r = [ones(n,1); linspace(1,0,n).'];
g = [linspace(0,1,n).'; linspace(1,0,n).'];
b = [linspace(0,1,n).'; ones(n,1)];
cmap = [r g b];
end
