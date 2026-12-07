%% attentional_field_analysis_N.m
% Tests attentional-field vs object-orientation: does T-D modulation vary with
% target arm position along the unit's preferred direction axis?

monkeySuffix = char("N");
cfg = config();

%% Parameters
iSite_local    = 203;   % local index into RFrange (1..nSites)
if ~exist('x_deg', 'var'), x_deg = 20; end  % set before running to override
timeBin        = 3;     % 1: [-200, 0]; 2: [40 - 240]; 3: [300:500]
maxBarFrac     = 0.18;  % max bar height as fraction of axisHalfLen
barHalfWFrac   = 0.010; % bar half-width as fraction of axisHalfLen
jitterFrac     = 0.040; % jitter as fraction of axisHalfLen
stimBackground = 0;     % 0 = auto (highest preferred-side response); or stimulus number

%% Load data
dirFile  = fullfile(cfg.matDir, sprintf('Attention_TargetSide_Tuning_IT_directiondelta_%s.mat', monkeySuffix));
tallFile = fullfile(cfg.matDir, sprintf('Tall_IT_lines_%s.mat', monkeySuffix));
assert(exist(dirFile,  'file') == 2, 'Missing %s — run Attention_TargetSide_Tuning_IT first.', dirFile);
assert(exist(tallFile, 'file') == 2, 'Missing %s — run Line_Stimuli_IT first.', tallFile);

BASE = load(dirFile, 'OUT').OUT;
assert(isfield(BASE,'FitLate') && isfield(BASE,'RFrange'), '%s: missing FitLate or RFrange.', dirFile);

FitLate   = BASE.FitLate;
RFrange   = BASE.RFrange(:); % IT sites
nSites    = numel(RFrange);
prefDeg   = mod([FitLate.prefDeg].', 360);   % [nSites x 1]
pLate     = [FitLate.pValueApprox].';        % [nSites x 1]
r2Late    = [FitLate.r2TrainPct].';          % [nSites x 1]
effLate   = [FitLate.effectRangeObs].';      % [nSites x 1]
isDirLate = isfinite(pLate) & (pLate < 0.05);

tuningQuality = sortrows(table((1:nSites).', RFrange, prefDeg, r2Late, effLate, pLate, isDirLate, ...
    'VariableNames', {'localIdx','globalIdx','prefDeg_deg','r2_pct','tuningDepth_z','pValue','isSigTuned'}), ...
    'r2_pct', 'descend');
fprintf('Direction-tuned (p<0.05, late): %d/%d\n', sum(isDirLate), nSites);
disp(tuningQuality(1:min(5, height(tuningQuality)), :));

Stall     = load(tallFile, 'ALLCOORDS', 'ALLTAB');
ALLCOORDS = Stall.ALLCOORDS;
ALLTAB    = Stall.ALLTAB;

% t_fig: midpoint of attended arm — (junction + tip) / 2, in screen-centred pixels
stimNames = fieldnames(ALLCOORDS);
[~, ordS] = sort(cellfun(@(f) sscanf(f, 'stim_%d'), stimNames));
stimNames  = stimNames(ordS);
nStim      = numel(stimNames);
t_fig      = nan(nStim, 2);
for k = 1:nStim
    sv         = double(ALLCOORDS.(stimNames{k}).s(:))';
    t_fig(k,:) = 0.5*(sv + double(ALLCOORDS.(stimNames{k}).t_fig(:))');
end

resp3binPath = fullfile(cfg.matDir, sprintf('SNR_capsules_%s_d12.mat', monkeySuffix));
assert(exist(resp3binPath, 'file') == 2, 'Missing %s', resp3binPath);
R3_full      = load_capsules_struct_exclusion_aware(resp3binPath, monkeySuffix, 'cfg', cfg);
R3.meanAct   = R3_full.meanAct(RFrange, :, :);
R3.meanSqAct = R3_full.meanSqAct(RFrange, :, :);
if isvector(R3_full.nTrials)
    R3.nTrials = R3_full.nTrials(:);
elseif ismatrix(R3_full.nTrials) && size(R3_full.nTrials,1) >= max(RFrange)
    R3.nTrials = R3_full.nTrials(RFrange, :);
else
    R3.nTrials = R3_full.nTrials;
end

Tall_IT = load(tallFile, 'Tall_IT').Tall_IT;
SNR     = compute_snr_per_color_sites(R3, Tall_IT, (1:nSites).', 'Verbose', false);

%% Single-unit setup
prefD  = prefDeg(iSite_local);
u_pref = [cosd(prefD),  sind(prefD)];
v_perp = [-sind(prefD), cosd(prefD)];   % perpendicular to preferred axis (90° CCW)

muSpont = SNR.muSpont(iSite_local);
sdSpont = SNR.sdSpont(iSite_local);
assert(isfinite(muSpont) && isfinite(sdSpont) && sdSpont > 0, ...
    'Invalid spontaneous statistics for site %d.', iSite_local);

rawAct    = double(squeeze(R3.meanAct(iSite_local, :, timeBin)));
act       = (rawAct(:) - muSpont) / sdSpont;        % z-scored activity [nStim x 1]
projAlong = t_fig * u_pref.';                        % target midpoint projection [nStim x 1]

%% Quartet direction histogram (use to tune x_deg before running figures)
angDiffs_all = mod((double(BASE.QuartetTable.targetDirDeg(:)) - prefD) + 180, 360) - 180;

fig_hist = figure('Color', 'w', 'NumberTitle', 'off', ...
    'Name', sprintf('Quartet orientation distribution — site %d', iSite_local), ...
    'Position', [100 500 580 320]);
ax_hist = axes(fig_hist);
histogram(ax_hist, angDiffs_all, -180:10:180, 'FaceColor', [0.72 0.72 0.72], 'EdgeColor', 'w', 'LineWidth', 0.8);
hold(ax_hist, 'on');
xline(ax_hist,  x_deg,       '--', 'Color', [0.18 0.47 0.71], 'LineWidth', 1.8, 'Label', sprintf('+%.0f°', x_deg),        'LabelVerticalAlignment', 'bottom', 'FontSize', 8);
xline(ax_hist, -x_deg,       '--', 'Color', [0.18 0.47 0.71], 'LineWidth', 1.8, 'Label', sprintf('\x2212%.0f°', x_deg),   'LabelVerticalAlignment', 'bottom', 'FontSize', 8);
xline(ax_hist,  180-x_deg,   '--', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.8, 'Label', sprintf('+%.0f°', 180-x_deg),   'LabelVerticalAlignment', 'bottom', 'FontSize', 8);
xline(ax_hist, -(180-x_deg), '--', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.8, 'Label', sprintf('\x2212%.0f°', 180-x_deg), 'LabelVerticalAlignment', 'bottom', 'FontSize', 8);
hold(ax_hist, 'off');
xlabel(ax_hist, 'Target direction relative to preferred direction (°)');
ylabel(ax_hist, 'Number of quartets');
title(ax_hist, sprintf('Site %d (global %d)  |  Pref = %.0f°  |  Filter: \\pm%.0f°', ...
    iSite_local, RFrange(iSite_local), prefD, x_deg), 'FontSize', 10, 'FontWeight', 'bold');
xlim(ax_hist, [-185 185]);  ax_hist.XTick = -180:45:180;  box(ax_hist, 'off');
fprintf('%d / %d quartets within ±%.0f° filter.\n', ...
    sum(abs(angDiffs_all) <= x_deg) + sum(abs(angDiffs_all) >= 180-x_deg), numel(angDiffs_all), x_deg);

%% Quartet filtering
% Pair A: {stimRef, stimRef+4}, dir = targetDirDeg.  Pair B: {stimRef+1, stimRef+5}, dir+180°.
% Average across pair members (same geometry, different color/cue).
QuartetTable = BASE.QuartetTable;
nQuartets    = height(QuartetTable);
stimRef_q    = double(QuartetTable.stimRef(:));
targetDir_q  = double(QuartetTable.targetDirDeg(:));

nKept = 0;
[bProj_pref, bProj_antip, bAct_pref, bAct_antip, bStimRef, bAntiRef] = deal(nan(nQuartets, 1));

for q = 1:nQuartets
    angDiff = mod((targetDir_q(q) - prefD) + 180, 360) - 180;
    pairA   = stimRef_q(q)   + [0 4]; 
    pairB   = stimRef_q(q)+1 + [0 4]; 

    if     abs(angDiff) <= x_deg,       prefPair = pairA;  antipPair = pairB;% within +- degrees
    elseif abs(angDiff) >= 180 - x_deg, prefPair = pairB;  antipPair = pairA;% within 180 +- degrees
    else,  continue;
    end
    if any(prefPair > nStim) || any(antipPair > nStim), continue; end
    
    % take mean act for purple and yellow
    ap = mean(act(prefPair),  'omitnan');
    aa = mean(act(antipPair), 'omitnan');
    if ~isfinite(ap) || ~isfinite(aa), continue; end

    nKept = nKept + 1;
    bProj_pref(nKept)  = projAlong(prefPair(1));
    bProj_antip(nKept) = projAlong(antipPair(1));
    bAct_pref(nKept)   = ap;
    bAct_antip(nKept)  = aa;
    bStimRef(nKept)    = prefPair(1);
    bAntiRef(nKept)    = antipPair(1);
end

bProj_pref  = bProj_pref(1:nKept);   bProj_antip = bProj_antip(1:nKept);
bAct_pref   = bAct_pref(1:nKept);    bAct_antip  = bAct_antip(1:nKept);
bStimRef    = bStimRef(1:nKept);      bAntiRef    = bAntiRef(1:nKept);

fprintf('Site %d (global %d | pref %.1f°): %d / %d quartets kept (x_deg = %.0f°).\n', ...
    iSite_local, RFrange(iSite_local), prefD, nKept, nQuartets, x_deg);
assert(nKept > 0, 'No quartets passed the angular filter — try increasing x_deg.');

%% Attentional field figure
axisHalfLen = max(abs([bProj_pref; bProj_antip])) * 1.45;
if ~isfinite(axisHalfLen) || axisHalfLen < 1, axisHalfLen = 5; end

maxBarDeg = maxBarFrac   * axisHalfLen;
barHalfW  = barHalfWFrac * axisHalfLen;
jitterAmt = jitterFrac   * axisHalfLen;
actMax    = max([bAct_pref; bAct_antip]);
if isempty(actMax) || ~isfinite(actMax) || actMax <= 0, actMax = 1; end
barScale  = maxBarDeg / actMax;

bgStimNum = stimBackground;
if bgStimNum == 0, [~, bgIdx] = max(bAct_pref); bgStimNum = bStimRef(bgIdx); end

colBlue = [0.35 0.65 0.95];
colGray = [0.72 0.72 0.72];
axisCol = [0.92 0.92 0.92];

fig = figure('Color', [0.5 0.5 0.5], 'NumberTitle', 'off', ...
    'Name', sprintf('Attentional field — site %d (pref %.0f°)', RFrange(iSite_local), prefD), ...
    'Position', [80 80 1024 768]);
ax = axes(fig, 'Position', [0 0 1 1]);
hold(ax, 'on');  axis(ax, 'off');

img_bg = render_stim_from_ALLCOORDS(ALLCOORDS, ALLTAB, bgStimNum);
[H_img, W_img] = size(img_bg, [1 2]);
image(ax, 'XData', [-W_img/2 W_img/2], 'YData', [H_img/2 -H_img/2], 'CData', img_bg);

plot(ax, [-12 12], [0 0], 'w-', 'LineWidth', 1.5, 'HandleVisibility', 'off');
plot(ax, [0 0], [-12 12], 'w-', 'LineWidth', 1.5, 'HandleVisibility', 'off');

axStart = -axisHalfLen * u_pref;
axEnd   =  axisHalfLen * u_pref;
plot(ax, [axStart(1) axEnd(1)], [axStart(2) axEnd(2)], '-', 'Color', axisCol, 'LineWidth', 1.2, 'HandleVisibility', 'off');
headLen = axisHalfLen * 0.04;
v_arr   = [-u_pref(2), u_pref(1)];
arr_p1  = axEnd - headLen*u_pref + 0.38*headLen*v_arr;
arr_p2  = axEnd - headLen*u_pref - 0.38*headLen*v_arr;
patch(ax, [axEnd(1) arr_p1(1) arr_p2(1)], [axEnd(2) arr_p1(2) arr_p2(2)], axisCol, 'EdgeColor', 'none', 'HandleVisibility', 'off');
text(ax, axEnd(1)+0.38*headLen*u_pref(1), axEnd(2)+0.38*headLen*u_pref(2), ...
    sprintf('Pref. dir.  %.0f°', prefD), 'HorizontalAlignment', 'center', 'FontSize', 9, 'Color', axisCol);

rng(42);
jitter = (rand(nKept, 1) - 0.5) * jitterAmt;

for b = 1:nKept
    anchor_p = (bProj_pref(b)  + jitter(b)) * u_pref;
    anchor_a = (bProj_antip(b) + jitter(b)) * u_pref;
    tMid_p   = t_fig(bStimRef(b), :);
    tMid_a   = t_fig(bAntiRef(b), :);

    plot(ax, [tMid_p(1) anchor_p(1)], [tMid_p(2) anchor_p(2)], '--', 'Color', colBlue, 'LineWidth', 0.7, 'HandleVisibility', 'off');
    afa_draw_bar(ax, anchor_p, u_pref,  v_perp, max(0, bAct_pref(b)) *barScale, barHalfW, colBlue, 0.85);

    plot(ax, [tMid_a(1) anchor_a(1)], [tMid_a(2) anchor_a(2)], '--', 'Color', colGray, 'LineWidth', 0.7, 'HandleVisibility', 'off');
    afa_draw_bar(ax, anchor_a, u_pref, -v_perp, max(0, bAct_antip(b))*barScale, barHalfW, colGray, 0.85);
end

h_blue = patch(ax, 'XData', nan, 'YData', nan, 'FaceColor', colBlue, 'EdgeColor', 'none');
h_gray = patch(ax, 'XData', nan, 'YData', nan, 'FaceColor', colGray, 'EdgeColor', 'none');
lg = legend(ax, [h_blue h_gray], {'Preferred', 'Anti-preferred'}, 'Location', 'southeast', 'Box', 'off', 'FontSize', 9);
lg.Color = 'none';  lg.TextColor = axisCol;

title(ax, sprintf('Attentional field  |  Site %d (global %d)  |  Pref = %.0f°  |  \\pm%.0f° filter  |  Late window', ...
    iSite_local, RFrange(iSite_local), prefD, x_deg), 'FontSize', 11, 'FontWeight', 'bold', 'Color', axisCol);
text(ax, 0.02, 0.96, sprintf('n = %d data points', 2*nKept), 'Units', 'normalized', ...
    'FontSize', 10, 'FontWeight', 'bold', 'Color', axisCol, 'VerticalAlignment', 'top', ...
    'HorizontalAlignment', 'left', 'HandleVisibility', 'off');
xlim(ax, [-W_img/2 W_img/2]);  ylim(ax, [-H_img/2 H_img/2]);
axis(ax, 'off');  hold(ax, 'off');

%% Scatter: activity and modulation vs position along preferred axis
% Flat slope → object-orientation; non-zero slope → attentional field.
juncProj = 0.5 * (bProj_pref + bProj_antip);
delta    = bAct_pref - bAct_antip;

fig2 = figure('Color', 'w', 'NumberTitle', 'off', ...
    'Name', sprintf('Activity vs position — site %d (pref %.0f°)', RFrange(iSite_local), prefD), ...
    'Position', [1120 80 820 430]);

ax2a = subplot(1, 2, 1, 'Parent', fig2);
hold(ax2a, 'on');
allX = [bProj_pref; bProj_antip];
xPad = (max(allX) - min(allX)) * 0.12;
rng(43);
xjit = (rand(nKept, 1) - 0.5) * (max(allX) - min(allX)) * 0.03;
plot(ax2a, [min(allX)-xPad max(allX)+xPad], [0 0], ':', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.8, 'HandleVisibility', 'off');
plot_regr(ax2a, bProj_antip, bAct_antip, colGray, 1.8);
plot_regr(ax2a, bProj_pref,  bAct_pref,  colBlue, 1.8);
scatter(ax2a, bProj_antip + xjit, bAct_antip, 38, colGray, 'filled', 'MarkerFaceAlpha', 0.70, 'DisplayName', 'Anti-preferred');
scatter(ax2a, bProj_pref  + xjit, bAct_pref,  38, colBlue, 'filled', 'MarkerFaceAlpha', 0.70, 'DisplayName', 'Preferred');
[rP, pP] = corr_rp(bProj_pref, bAct_pref);   [rA, pA] = corr_rp(bProj_antip, bAct_antip);
text(ax2a, 0.04, 0.97, sprintf('Pref:  r = %.2f, p = %.3f', rP, pP), 'Units', 'normalized', 'FontSize', 8, 'Color', colBlue,    'VerticalAlignment', 'top');
text(ax2a, 0.04, 0.89, sprintf('Anti:  r = %.2f, p = %.3f', rA, pA), 'Units', 'normalized', 'FontSize', 8, 'Color', colGray*0.7, 'VerticalAlignment', 'top');
xlim(ax2a, [min(allX)-xPad max(allX)+xPad]);
xlabel(ax2a, 'Target midpoint position along preferred axis (px)');
ylabel(ax2a, 'Activity (z-score)');
title(ax2a, 'Activity vs position');
legend(ax2a, 'Location', 'best', 'Box', 'off', 'FontSize', 9);
box(ax2a, 'off');  hold(ax2a, 'off');

ax2b = subplot(1, 2, 2, 'Parent', fig2);
hold(ax2b, 'on');
jPad = max((max(juncProj) - min(juncProj)) * 0.12, 1);
xjit_j = (rand(nKept, 1) - 0.5) * max(max(juncProj) - min(juncProj), 1) * 0.03;
plot(ax2b, [min(juncProj)-jPad max(juncProj)+jPad], [0 0], ':', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.8, 'HandleVisibility', 'off');
plot_regr(ax2b, juncProj, delta, [0.25 0.25 0.25], 2.0);
scatter(ax2b, juncProj + xjit_j, delta, 42, colBlue - colGray*0.4, 'filled', 'MarkerFaceAlpha', 0.70, 'HandleVisibility', 'off');
[rD, pD] = corr_rp(juncProj, delta);
text(ax2b, 0.04, 0.97, sprintf('r = %.2f,  p = %.3f', rD, pD),          'Units', 'normalized', 'FontSize', 9, 'Color', [0.2 0.2 0.2], 'VerticalAlignment', 'top');
xlim(ax2b, [min(juncProj)-jPad max(juncProj)+jPad]);
xlabel(ax2b, 'Junction position along preferred axis (px)');
ylabel(ax2b, '\DeltaActivity: preferred - anti-preferred (z-score)');
title(ax2b, 'Attentional modulation vs position');
box(ax2b, 'off');  hold(ax2b, 'off');

sgtitle(fig2, sprintf('Site %d (global %d)  |  Pref = %.0f°  |  \\pm%.0f° filter  |  Late window', ...
    iSite_local, RFrange(iSite_local), prefD, x_deg), 'FontSize', 10, 'FontWeight', 'bold');

if exist('outDir', 'var') && ~isempty(outDir) && exist(outDir, 'dir')
    fnBase = sprintf('AFA_example_site%d_%s_%ddeg', iSite_local, monkeySuffix, x_deg);
    drawnow;
    print(fig,  fullfile(outDir, [fnBase '_field.png']),    '-dpng', '-r150');
    print(fig2, fullfile(outDir, [fnBase '_activity.png']), '-dpng', '-r150');
    fprintf('Saved example unit figures to %s\n', outDir);
end

%% Population regression + AIC (direction-tuned units only)
% For each direction-tuned unit: fit OLS regressions predicting z-scored
% activity from normalised position along the preferred axis, separately
% for targets rotating toward vs away from preferred, and combined.
% AIC comparison: dAIC = AIC_combined - AIC_separate  (positive = separate better).

minQuartets = 5;
tuned_idx   = find(isDirLate);
nTuned      = numel(tuned_idx);
rCount      = 0;
RESULTS     = struct([]);

for ii = 1:nTuned
    iS  = tuned_idx(ii);
    muS = SNR.muSpont(iS);
    sdS = SNR.sdSpont(iS);
    if ~(isfinite(muS) && isfinite(sdS) && sdS > 0), continue; end

    prefD_i = prefDeg(iS);
    u_i     = [cosd(prefD_i), sind(prefD_i)];
    act_i   = (double(squeeze(R3.meanAct(iS, :, timeBin))) - muS) / sdS;
    act_i   = act_i(:);
    proj_i  = t_fig * u_i.';

    nK = 0;
    [bPP, bPA, bAP, bAA] = deal(nan(nQuartets, 1));
    for q = 1:nQuartets
        angDiff_q = mod((targetDir_q(q) - prefD_i) + 180, 360) - 180;
        pairA_q   = stimRef_q(q)   + [0 4];
        pairB_q   = stimRef_q(q)+1 + [0 4];
        if     abs(angDiff_q) <= x_deg,       ppq = pairA_q; apq = pairB_q; % ppq: Target facing preferred; apq: target facing anti-preferred 
        elseif abs(angDiff_q) >= 180 - x_deg, ppq = pairB_q; apq = pairA_q;
        else,  continue; end
        if any(ppq > nStim) || any(apq > nStim), continue; end
        ap_q = mean(act_i(ppq), 'omitnan'); % mean activity over y and purple pref
        aa_q = mean(act_i(apq), 'omitnan'); % mean activity over y and purple anti-pref
        if ~isfinite(ap_q) || ~isfinite(aa_q), continue; end
        nK = nK + 1;
        bPP(nK) = proj_i(ppq(1));   % pixels along axis; N: first stimulus of pair (mirrors single-unit section)
        bPA(nK) = proj_i(apq(1));
        bAP(nK) = ap_q; 
        bAA(nK) = aa_q;
    end

    if nK < minQuartets, continue; end
    bPP = bPP(1:nK); bPA = bPA(1:nK); bAP = bAP(1:nK); bAA = bAA(1:nK);

    xT = bPP;   xA = bPA;   % absolute pixel positions along preferred axis
    % Three OLS fits: toward, away, combined
    pT = polyfit(xT,bAP,1);
    pA = polyfit(xA,bAA,1);
    pC = polyfit([xT; xA], [bAP; bAA], 1);

    RSS_t   = sum((bAP - polyval(pT, xT)).^2);
    RSS_a   = sum((bAA - polyval(pA, xA)).^2);
    RSS_sep = RSS_t + RSS_a;          % separate models: k=4
    RSS_c   = sum(([bAP; bAA] - polyval(pC, [xT; xA])).^2);  % combined: k=2
    if RSS_sep <= 0 || RSS_c <= 0, continue; end

    n        = 2 * nK;
    AIC_sep  = n * log(RSS_sep / n) + 2*4;
    AIC_comb = n * log(RSS_c   / n) + 2*2;
    rCount = rCount + 1;
    RESULTS(rCount).globalIdx      = RFrange(iS);
    RESULTS(rCount).localIdx       = iS;
    RESULTS(rCount).prefDeg        = prefD_i;
    RESULTS(rCount).nKept          = nK;
    RESULTS(rCount).slope_t        = pT(1);
    RESULTS(rCount).intercept_t    = pT(2);
    RESULTS(rCount).slope_a        = pA(1);
    RESULTS(rCount).intercept_a    = pA(2);
    RESULTS(rCount).slope_c        = pC(1);
    RESULTS(rCount).intercept_c    = pC(2);
    RESULTS(rCount).RSS_t          = RSS_t;
    RESULTS(rCount).RSS_a          = RSS_a;
    RESULTS(rCount).RSS_sep        = RSS_sep;
    RESULTS(rCount).RSS_c          = RSS_c;
    RESULTS(rCount).AIC_sep        = AIC_sep;
    RESULTS(rCount).AIC_comb       = AIC_comb;
    RESULTS(rCount).separateBetter = AIC_sep < AIC_comb;   % 1 = separate models win
    RESULTS(rCount).xT             = xT;
    RESULTS(rCount).xA             = xA;
    RESULTS(rCount).yT             = bAP;
    RESULTS(rCount).yA             = bAA;
end

fprintf('AIC regression: %d / %d direction-tuned units included; %d (%.0f%%) favour separate models.\n', ...
    rCount, nTuned, sum([RESULTS.separateBetter]), 100*mean([RESULTS.separateBetter]));
if rCount > 0
    if ~exist('outDir', 'var') || isempty(outDir), outDir = cfg.resultsDir; end
    if ~exist(outDir, 'dir'), mkdir(outDir); end
    outFile = fullfile(outDir, sprintf('afa_regression_aic_%s_%ddeg.mat', monkeySuffix, x_deg));
    save(outFile, 'RESULTS', 'monkeySuffix', 'x_deg', 'timeBin', 'minQuartets');
    fprintf('Saved: %s\n', outFile);
end

%% Local functions

function afa_draw_bar(ax, anchor, u_axis, v_dir, barLen, halfW, faceCol, alpha)
if barLen <= 0, return; end
c1 = anchor - halfW*u_axis;  c2 = anchor + halfW*u_axis;
c3 = c2 + barLen*v_dir;      c4 = c1 + barLen*v_dir;
patch(ax, [c1(1) c2(1) c3(1) c4(1)], [c1(2) c2(2) c3(2) c4(2)], faceCol, ...
    'EdgeColor', 'none', 'FaceAlpha', alpha, 'HandleVisibility', 'off');
end

function plot_regr(ax, x, y, col, lw)
% OLS regression line with 95% CI band.
n = numel(x);
if n < 3, return; end
p_   = polyfit(x, y, 1);
xRng = max(x) - min(x);
xf   = linspace(min(x)-xRng*0.05, max(x)+xRng*0.05, 120)';
yf   = polyval(p_, xf);
rmse = sqrt(sum((y - polyval(p_,x)).^2) / (n-2));
se   = rmse * sqrt(1/n + (xf - mean(x)).^2 / sum((x - mean(x)).^2));
try; tcrit = tinv(0.975, n-2); catch; tcrit = 1.96; end
patch(ax, [xf; flipud(xf)], [yf+tcrit*se; flipud(yf-tcrit*se)], col, ...
    'FaceAlpha', 0.13, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(ax, xf, yf, '-', 'Color', col, 'LineWidth', lw, 'HandleVisibility', 'off');
end

function [rv, pv] = corr_rp(x, y)
% Pearson r and two-tailed p-value (no toolbox dependency).
xc = x - mean(x);  yc = y - mean(y);
rv = sum(xc.*yc) / sqrt(sum(xc.^2)*sum(yc.^2));
tv = rv * sqrt((numel(x)-2) / max(1-rv^2, 1e-12));
try; pv = 2*(1 - tcdf(abs(tv), numel(x)-2)); catch; pv = 2*(1-normcdf(abs(tv))); end
end
