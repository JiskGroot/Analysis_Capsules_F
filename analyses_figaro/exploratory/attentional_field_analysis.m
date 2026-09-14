%% attentional_field_analysis.m
% script used to analyse two opposing hyptoheses
% attentional field: The stimulus orientation with target and distractors
% located in specific hemifields is the result of an attentional field
% property embedded in the neural response of the unit. Attentional
% modulation is greater when the target is further within the attentional
% field.
% Object-orientated: The attentinoal modulation is based on the orientation
% of the stimuli (T-D orientation), therefore the attentinoal modulation
% should be independent on stimulus located on the visual field, only
% affected by the T-D orientation to the prefered direction.
monkeySuffix = "F";
monkeySuffix = char(monkeySuffix);
cfg = config_figaro();

dirFile  = fullfile(cfg.matDir, sprintf('Attention_TargetSide_Tuning_IT_directiondelta_%s.mat', monkeySuffix));
tallFile = fullfile(cfg.matDir, sprintf('Tall_IT_lines_%s.mat', monkeySuffix));

assert(exist(dirFile,  'file') == 2, 'Missing %s — run Attention_TargetSide_Tuning_IT first.', dirFile);
assert(exist(tallFile, 'file') == 2, 'Missing %s — run Line_Stimuli_IT first.', tallFile);

% Load preferred-direction fit
Sdir = load(dirFile, 'OUT');
BASE = Sdir.OUT;
assert(isfield(BASE, 'FitLate') && isfield(BASE, 'RFrange'), ...
    '%s must contain FitLate and RFrange.', dirFile);

FitLate   = BASE.FitLate;
RFrange   = BASE.RFrange(:);
nSites    = numel(RFrange);
prefDeg   = mod([FitLate.prefDeg].', 360);   % [nSites x 1]
pLate     = [FitLate.pValueApprox].';        % [nSites x 1]  permutation p-value for direction tuning
r2Late    = [FitLate.r2TrainPct].';          % [nSites x 1]  % variance explained by von Mises fit
effLate   = [FitLate.effectRangeObs].';      % [nSites x 1]  tuning depth (max-min, z-score units)
isDirLate = isfinite(pLate) & (pLate < 0.05);

% Tuning quality table — inspect in the workspace to rank units by preference strength.
% Sorted by R² descending: high r2_pct = strong, reliable direction preference.
tuningQuality = table( ...
    (1:nSites).', RFrange, prefDeg, r2Late, effLate, pLate, isDirLate, ...
    'VariableNames', {'localIdx','globalIdx','prefDeg_deg','r2_pct','tuningDepth_z','pValue','isSigTuned'});
tuningQuality = sortrows(tuningQuality, 'r2_pct', 'descend');
fprintf('Direction-tuned units (p < 0.05, late window): %d / %d\n', sum(isDirLate), nSites);
fprintf('Top 5 by R^2 (late window):\n');
disp(tuningQuality(1:min(5, height(tuningQuality)), :));

% Load stimulus geometry (ALLCOORDS + ALLTAB for rendering)
Stall = load(tallFile, 'ALLCOORDS', 'ALLTAB', 'RFrange');
assert(isfield(Stall, 'ALLCOORDS'), '%s must contain ALLCOORDS.', tallFile);
assert(isfield(Stall, 'ALLTAB'),    '%s must contain ALLTAB.',    tallFile);
ALLCOORDS = Stall.ALLCOORDS;
ALLTAB    = Stall.ALLTAB;

stimNames = fieldnames(ALLCOORDS);                     % stim_1, stim_2, ...
stimNums  = cellfun(@(f) sscanf(f, 'stim_%d'), stimNames);
[stimNums, ordS] = sort(stimNums(:));
stimNames = stimNames(ordS);
nStim = numel(stimNums);

% Extract T-center positions for every stimulus
% t_fig / t_back are the MIDPOINTS of each arm (0.5 * (junction + tip))
t_fig  = nan(nStim, 2);
t_back = nan(nStim, 2);
s_junc = nan(nStim, 2);   % junction point shared by both arms

for k = 1:nStim
    f = stimNames{k};
    sv = double(ALLCOORDS.(f).s(:))';
    s_junc(k, :) = sv;
    t_fig(k, :)  = 0.5*(sv + double(ALLCOORDS.(f).t_fig(:))');
    t_back(k, :) = 0.5*(sv + double(ALLCOORDS.(f).t_back(:))');
end

pairMid = 0.5 * (t_fig + t_back);   % [nStim x 2]

% Compute projection of figure-T along each site's preferred direction
% u(iSite,:) = [cosd(prefDeg(iSite))  sind(prefDeg(iSite))]
u = [cosd(prefDeg), sind(prefDeg)];   % [nSites x 2]

% projFig(iSite, stim) = t_fig(stim,:) * u(iSite,:)'
projFig       = u * t_fig.';          % [nSites x nStim]

% projFigRelMid: positive means figure-T is on the preferred side of midpoint
projFigRelMid = u * (t_fig - pairMid).';   % [nSites x nStim]


%% =========================================================================
%% ATTENTIONAL FIELD VISUALIZATION
%% =========================================================================
%
%  For one IT unit: shows the late-window normalized response as bars drawn
%  perpendicular to the preferred-direction axis, anchored at the point where
%  each stimulus's target arm midpoint projects onto that axis.
%
%  Blue bars  (extend to one side)  : target arm in the preferred direction
%  Gray bars  (extend to other side): target arm in the anti-preferred direction
%
%  The x_deg parameter restricts which quartets are included — only those
%  whose target-direction axis falls within ±x_deg of the unit's preferred
%  direction.
%
%  Two schematic stimuli are drawn along the axis to illustrate the layout.

%% --- Parameters (edit these) ---
iSite_local  = 277;   % local index into RFrange (1 .. nSites)153
x_deg        = 30;    % angular filter: include quartets within ±x_deg of prefDeg
timeBin      = 3;     % 2 = early window,  3 = late window
% Size parameters are fractions of axisHalfLen — auto-scale to any unit's visual field.
maxBarFrac   = 0.18;  % max bar height  = this fraction of axisHalfLen
barHalfWFrac = 0.010; % bar half-width  = this fraction of axisHalfLen
jitterFrac   = 0.008; % jitter along axis    = this fraction of axisHalfLen
stimBackground = 0;   % 0 = auto (highest pref-side activity); or stimulus number

%% --- Preferred direction vectors for this site ---
prefD  = prefDeg(iSite_local);
u_pref = [cosd(prefD),  sind(prefD)];    % unit vector along preferred direction
v_perp = [-sind(prefD), cosd(prefD)];   % perpendicular (90° CCW): blue bars extend here

%% --- Histogram: quartet orientations relative to preferred direction ---
%  Run this first to choose x_deg before the main figure.
%  Blue dashed lines show the current ±x_deg window (preferred side).
%  Gray dashed lines show the mirror anti-preferred window (±(180-x_deg)).
angDiffs_all = mod((double(BASE.QuartetTable.targetDirDeg(:)) - prefD) + 180, 360) - 180;

fig_hist = figure('Color', 'w', ...
    'Name', sprintf('Quartet orientation distribution — site %d', iSite_local), ...
    'NumberTitle', 'off', 'Position', [100 500 580 320]);
ax_hist = axes(fig_hist);
histogram(ax_hist, angDiffs_all, -180:10:180, ...
    'FaceColor', [0.72 0.72 0.72], 'EdgeColor', 'w', 'LineWidth', 0.8);
hold(ax_hist, 'on');
xline(ax_hist,  x_deg,         '--', 'Color', [0.18 0.47 0.71], 'LineWidth', 1.8, ...
    'Label', sprintf('+%.0f°', x_deg),       'LabelVerticalAlignment', 'bottom', 'FontSize', 8);
xline(ax_hist, -x_deg,         '--', 'Color', [0.18 0.47 0.71], 'LineWidth', 1.8, ...
    'Label', sprintf('\x2212%.0f°', x_deg),  'LabelVerticalAlignment', 'bottom', 'FontSize', 8);
xline(ax_hist,  180 - x_deg,   '--', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.8, ...
    'Label', sprintf('+%.0f°', 180-x_deg),   'LabelVerticalAlignment', 'bottom', 'FontSize', 8);
xline(ax_hist, -(180 - x_deg), '--', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.8, ...
    'Label', sprintf('\x2212%.0f°', 180-x_deg), 'LabelVerticalAlignment', 'bottom', 'FontSize', 8);
hold(ax_hist, 'off');
xlabel(ax_hist, 'Target direction relative to preferred direction (°)');
ylabel(ax_hist, 'Number of quartets');
title(ax_hist, sprintf('Site %d (global %d)  |  Pref = %.0f°  |  Current filter: \\pm%.0f°', ...
    iSite_local, RFrange(iSite_local), prefD, x_deg), 'FontSize', 10, 'FontWeight', 'bold');
xlim(ax_hist, [-185 185]);
ax_hist.XTick = -180:45:180;
box(ax_hist, 'off');

nInFilter = sum(abs(angDiffs_all) <= x_deg) + sum(abs(angDiffs_all) >= 180 - x_deg);
fprintf('Histogram: %d / %d quartets within ±%.0f° filter.\n', ...
    nInFilter, numel(angDiffs_all), x_deg);

%% --- Load 3-bin response data ---
resp3binPath = fullfile(cfg.matDir, sprintf('SNR_capsules_%s_d12.mat', monkeySuffix));
assert(exist(resp3binPath, 'file') == 2, 'Missing %s', resp3binPath);
R3_full = load_capsules_struct_exclusion_aware(resp3binPath, monkeySuffix, 'cfg', cfg);
R3.meanAct   = R3_full.meanAct(RFrange, :, :);
R3.meanSqAct = R3_full.meanSqAct(RFrange, :, :);
if isvector(R3_full.nTrials)
    R3.nTrials = R3_full.nTrials(:);
elseif ismatrix(R3_full.nTrials) && size(R3_full.nTrials,1) >= max(RFrange)
    R3.nTrials = R3_full.nTrials(RFrange, :);
else
    R3.nTrials = R3_full.nTrials;
end

%% --- Spontaneous rate for normalization ---
Stall2  = load(tallFile, 'Tall_IT');
Tall_IT = Stall2.Tall_IT;
SNR     = compute_snr_per_color_sites(R3, Tall_IT, (1:nSites).', 'Verbose', false);
muSpont = SNR.muSpont(iSite_local);
sdSpont = SNR.sdSpont(iSite_local);
assert(isfinite(muSpont) && isfinite(sdSpont) && sdSpont > 0, ...
    'Invalid spontaneous statistics for site %d — cannot normalize.', iSite_local);

%% --- Normalized activity for this site, late window [nStim x 1] ---
rawAct = squeeze(double(R3.meanAct(iSite_local, :, timeBin)));
act    = (rawAct(:) - muSpont) / sdSpont;

%% --- Project target midpoints onto this site's preferred axis [nStim x 1] ---
projAlong = t_fig * u_pref.';

%% --- Quartet → pair A / pair B mapping, then filter by x_deg ---
%
%  Each quartet q has four stimuli:
%    Pair A: { stimRef(q),   stimRef(q)+4 }  target direction = targetDirDeg(q)
%    Pair B: { stimRef(q)+1, stimRef(q)+5 }  target direction = targetDirDeg(q)+180°
%
%  We average across the two members of each pair (they share geometry,
%  differ only in cue/color).

QuartetTable = BASE.QuartetTable;
nQuartets    = height(QuartetTable);
stimRef_q    = double(QuartetTable.stimRef(:));
targetDir_q  = double(QuartetTable.targetDirDeg(:));

nKept       = 0;
bProj_pref  = nan(nQuartets, 1);
bProj_antip = nan(nQuartets, 1);
bAct_pref   = nan(nQuartets, 1);
bAct_antip  = nan(nQuartets, 1);
bStimRef    = nan(nQuartets, 1);   % first stim of pref pair (background + projection line)
bAntiRef    = nan(nQuartets, 1);   % first stim of anti-pref pair (projection line)

for q = 1:nQuartets
    sRef    = stimRef_q(q);
    tDir    = targetDir_q(q);

    % Signed angular difference from preferred direction [-180, 180]
    angDiff = mod((tDir - prefD) + 180, 360) - 180;

    pairA = [sRef,   sRef + 4];
    pairB = [sRef+1, sRef + 5];

    if abs(angDiff) <= x_deg
        % Pair A target direction ≈ prefD → preferred (blue)
        prefPair  = pairA;
        antipPair = pairB;
    elseif abs(angDiff) >= 180 - x_deg
        % Pair B target direction ≈ prefD → preferred (blue)
        prefPair  = pairB;
        antipPair = pairA;
    else
        continue;   % this quartet's direction deviates too much
    end

    if any(prefPair > nStim) || any(antipPair > nStim), continue; end

    ap = mean(act(prefPair),  'omitnan');
    aa = mean(act(antipPair), 'omitnan');
    if ~isfinite(ap) || ~isfinite(aa), continue; end

    nKept = nKept + 1;
    bProj_pref(nKept)  = mean(projAlong(prefPair));
    bProj_antip(nKept) = mean(projAlong(antipPair));
    bAct_pref(nKept)   = ap;
    bAct_antip(nKept)  = aa;
    bStimRef(nKept)    = prefPair(1);
    bAntiRef(nKept)    = antipPair(1);
end

bProj_pref  = bProj_pref(1:nKept);
bProj_antip = bProj_antip(1:nKept);
bAct_pref   = bAct_pref(1:nKept);
bAct_antip  = bAct_antip(1:nKept);
bStimRef    = bStimRef(1:nKept);
bAntiRef    = bAntiRef(1:nKept);

fprintf('Site %d (global %d | pref %.1f°): %d / %d quartets kept (x_deg = %.0f°).\n', ...
    iSite_local, RFrange(iSite_local), prefD, nKept, nQuartets, x_deg);
assert(nKept > 0, 'No quartets passed the angular filter — try increasing x_deg.');

%% --- Axis extent, derived sizes, and bar scale ---
axisHalfLen = max(abs([bProj_pref; bProj_antip])) * 1.45;
if ~isfinite(axisHalfLen) || axisHalfLen < 1, axisHalfLen = 5; end

% All visual-degree sizes derived from axisHalfLen so they scale automatically
maxBarDeg = maxBarFrac   * axisHalfLen;
barHalfW  = barHalfWFrac * axisHalfLen;
jitterAmt = jitterFrac   * axisHalfLen;

actAll = [bAct_pref; bAct_antip];
actMax = max(actAll(isfinite(actAll) & actAll > 0));
if isempty(actMax) || ~isfinite(actMax), actMax = 1; end
barScale = maxBarDeg / actMax;   % visual degrees per z-score unit

%% --- Choose background stimulus ---
if stimBackground == 0
    [~, bgIdx] = max(bAct_pref);
    bgStimNum  = bStimRef(bgIdx);
else
    bgStimNum  = stimBackground;
end
bgField = sprintf('stim_%d', bgStimNum);

%% --- Figure setup ---
colBlue = [0.35 0.65 0.95];
colGray = [0.72 0.72 0.72];
colRed  = [0.95 0.25 0.25];

fig = figure('Color', [0.5 0.5 0.5], ...
    'Name', sprintf('Attentional field — site %d (pref %.0f°)', RFrange(iSite_local), prefD), ...
    'NumberTitle', 'off', 'Position', [80 80 1024 768]);
ax = axes(fig, 'Position', [0 0 1 1]);
hold(ax, 'on');
axis(ax, 'off');

%% --- Rendered stimulus image as background (same as movie scripts) ---
% render_stim_from_ALLCOORDS draws the stimulus in pixel space [H x W x 3]
% where pixel (c, r) maps to visual degrees (c - W/2, H/2 - r).
% We display it on the visual-degree axes using those exact coordinates.
% After all drawing we zoom the axes back into the data region.
img_bg  = render_stim_from_ALLCOORDS(ALLCOORDS, ALLTAB, bgStimNum);
W_img   = size(img_bg, 2);
H_img   = size(img_bg, 1);
image(ax, 'XData', [-W_img/2, W_img/2], 'YData', [H_img/2, -H_img/2], 'CData', img_bg);
fprintf('Background stimulus: %s\n', bgField);

% Fixation cross at screen center (0,0)
fixLen = 12;   % half-length in pixels (coordinate units)
plot(ax, [-fixLen fixLen], [0 0], 'w-', 'LineWidth', 1.5, 'HandleVisibility', 'off');
plot(ax, [0 0], [-fixLen fixLen], 'w-', 'LineWidth', 1.5, 'HandleVisibility', 'off');

%% --- Preferred direction axis line ---
axisCol = [0.92 0.92 0.92];   % light gray — visible on dark background
axStart = -axisHalfLen * u_pref;
axEnd   =  axisHalfLen * u_pref;
plot(ax, [axStart(1) axEnd(1)], [axStart(2) axEnd(2)], '-', ...
    'Color', axisCol, 'LineWidth', 1.2, 'HandleVisibility', 'off');

% Arrowhead at the preferred end
headLen  = axisHalfLen * 0.04;
v_arr    = [-u_pref(2), u_pref(1)];
arr_p1   = axEnd - headLen*u_pref + 0.38*headLen*v_arr;
arr_p2   = axEnd - headLen*u_pref - 0.38*headLen*v_arr;
patch(ax, [axEnd(1) arr_p1(1) arr_p2(1)], [axEnd(2) arr_p1(2) arr_p2(2)], ...
    axisCol, 'EdgeColor', 'none', 'HandleVisibility', 'off');

text(ax, axEnd(1) + 0.38*headLen*u_pref(1), axEnd(2) + 0.38*headLen*u_pref(2), ...
    sprintf('Pref. dir.  %.0f°', prefD), ...
    'HorizontalAlignment', 'center', 'FontSize', 9, 'Color', axisCol);

%% --- Data bars ---
rng(42);   % reproducible jitter
jitter = (rand(nKept, 1) - 0.5) * jitterAmt;

for b = 1:nKept
    % Preferred-side (blue): bar + dashed line from actual target midpoint to axis
    proj_p   = bProj_pref(b) + jitter(b);
    anchor_p = proj_p * u_pref;
    len_p    = max(0, bAct_pref(b)) * barScale;
    tMid_p   = t_fig(bStimRef(b), :);
    plot(ax, [tMid_p(1) anchor_p(1)], [tMid_p(2) anchor_p(2)], '--', ...
        'Color', colBlue, 'LineWidth', 0.7, 'HandleVisibility', 'off');
    afa_draw_bar(ax, anchor_p, u_pref,  v_perp, len_p, barHalfW, colBlue, 0.85);

    % Anti-preferred-side (gray): bar + dashed line from actual target midpoint to axis
    proj_a   = bProj_antip(b) + jitter(b);
    anchor_a = proj_a * u_pref;
    len_a    = max(0, bAct_antip(b)) * barScale;
    tMid_a   = t_fig(bAntiRef(b), :);
    plot(ax, [tMid_a(1) anchor_a(1)], [tMid_a(2) anchor_a(2)], '--', ...
        'Color', colGray, 'LineWidth', 0.7, 'HandleVisibility', 'off');
    afa_draw_bar(ax, anchor_a, u_pref, -v_perp, len_a, barHalfW, colGray, 0.85);
end

%% --- Activity scale bar (at the positive end of the axis) ---
% scaleAnchor = axEnd + 0.75 * axisHalfLen * 0.12 * u_pref;
% draw_scale_bar(ax, scaleAnchor, u_pref, v_perp, barScale, barHalfW);

%% --- Legend and title ---
h_blue = patch(ax, 'XData', nan, 'YData', nan, 'FaceColor', colBlue, 'EdgeColor', 'none');
h_gray = patch(ax, 'XData', nan, 'YData', nan, 'FaceColor', colGray, 'EdgeColor', 'none');
lg = legend(ax, [h_blue, h_gray], {'Preferred direction', 'Anti-preferred direction'}, ...
    'Location', 'southeast', 'Box', 'off', 'FontSize', 9);
lg.Color      = 'none';
lg.TextColor  = [0.92 0.92 0.92];

title(ax, sprintf('Attentional field  |  Site %d (global %d)  |  Pref = %.0f°  |  \\pm%.0f° filter  |  Late window', ...
    iSite_local, RFrange(iSite_local), prefD, x_deg), ...
    'FontSize', 11, 'FontWeight', 'bold', 'Color', [0.92 0.92 0.92]);

% Show the full screen (image extent = W_img x H_img pixels centred at 0,0)
xlim(ax, [-W_img/2, W_img/2]);
ylim(ax, [-H_img/2, H_img/2]);
axis(ax, 'off');

hold(ax, 'off');


%% =========================================================================
%% Scatter figure: activity and modulation vs position along preferred axis
%% =========================================================================
%
%  Panel 1 — Activity vs position:
%    Each quartet gives two dots: preferred (blue) at bProj_pref and
%    anti-preferred (gray) at bProj_antip. A regression line is fitted for
%    each group. If activity is flat across positions → object-orientation
%    hypothesis; if it varies → attentional field hypothesis.
%
%  Panel 2 — Attentional modulation vs junction position:
%    Y = bAct_pref - bAct_antip per quartet (T-D delta, sign-corrected).
%    X = 0.5*(bProj_pref + bProj_antip) ≈ junction projection on preferred axis.
%    A non-zero slope supports the attentional field hypothesis; a flat
%    regression at a constant positive offset supports object orientation.

juncProj = 0.5 * (bProj_pref + bProj_antip);   % junction projection (px)
delta    = bAct_pref - bAct_antip;              % attentional modulation

fig2 = figure('Color', 'w', ...
    'Name', sprintf('Activity vs position — site %d (pref %.0f°)', RFrange(iSite_local), prefD), ...
    'NumberTitle', 'off', 'Position', [1120 80 820 430]);

% ---- Panel 1: activity vs target-arm position ----
ax2a = subplot(1, 2, 1, 'Parent', fig2);
hold(ax2a, 'on');

allX  = [bProj_pref; bProj_antip];
xRng2 = max(allX) - min(allX);
xPad  = xRng2 * 0.12;

plot(ax2a, [min(allX)-xPad, max(allX)+xPad], [0 0], ':', ...
    'Color', [0.75 0.75 0.75], 'LineWidth', 0.8, 'HandleVisibility', 'off');

plot_regr(ax2a, bProj_antip, bAct_antip,  colGray, 1.8);
plot_regr(ax2a, bProj_pref,  bAct_pref,   colBlue, 1.8);

scatter(ax2a, bProj_antip, bAct_antip, 38, colGray, 'filled', ...
    'MarkerFaceAlpha', 0.70, 'DisplayName', 'Anti-preferred');
scatter(ax2a, bProj_pref,  bAct_pref,  38, colBlue, 'filled', ...
    'MarkerFaceAlpha', 0.70, 'DisplayName', 'Preferred');

[rP, pP] = corr_rp(bProj_pref,  bAct_pref);
[rA, pA] = corr_rp(bProj_antip, bAct_antip);
text(ax2a, 0.04, 0.97, sprintf('Pref:   r = %.2f, p = %.3f', rP, pP), ...
    'Units', 'normalized', 'FontSize', 8, 'Color', colBlue, ...
    'VerticalAlignment', 'top');
text(ax2a, 0.04, 0.89, sprintf('Anti:    r = %.2f, p = %.3f', rA, pA), ...
    'Units', 'normalized', 'FontSize', 8, 'Color', colGray*0.7, ...
    'VerticalAlignment', 'top');

xlim(ax2a, [min(allX)-xPad, max(allX)+xPad]);
xlabel(ax2a, 'Target midpoint position along preferred axis (px)');
ylabel(ax2a, 'Activity (z-score)');
title(ax2a, 'Activity vs spatial position');
legend(ax2a, 'Location', 'best', 'Box', 'off', 'FontSize', 9);
box(ax2a, 'off');
hold(ax2a, 'off');

% ---- Panel 2: T-D modulation vs junction position ----
ax2b = subplot(1, 2, 2, 'Parent', fig2);
hold(ax2b, 'on');

jRng = max(juncProj) - min(juncProj);
jPad = max(jRng * 0.12, 1);

plot(ax2b, [min(juncProj)-jPad, max(juncProj)+jPad], [0 0], ':', ...
    'Color', [0.75 0.75 0.75], 'LineWidth', 0.8, 'HandleVisibility', 'off');

plot_regr(ax2b, juncProj, delta, [0.25 0.25 0.25], 2.0);
scatter(ax2b, juncProj, delta, 42, colBlue - colGray*0.4, 'filled', ...
    'MarkerFaceAlpha', 0.70, 'HandleVisibility', 'off');

[rD, pD] = corr_rp(juncProj, delta);
text(ax2b, 0.04, 0.97, sprintf('r = %.2f,  p = %.3f', rD, pD), ...
    'Units', 'normalized', 'FontSize', 9, 'Color', [0.2 0.2 0.2], ...
    'VerticalAlignment', 'top');
text(ax2b, 0.04, 0.88, 'Flat \rightarrow object-orientation', ...
    'Units', 'normalized', 'FontSize', 8, 'Color', [0.5 0.5 0.5], ...
    'VerticalAlignment', 'top');
text(ax2b, 0.04, 0.81, 'Slope \neq 0 \rightarrow attentional field', ...
    'Units', 'normalized', 'FontSize', 8, 'Color', [0.5 0.5 0.5], ...
    'VerticalAlignment', 'top');

xlim(ax2b, [min(juncProj)-jPad, max(juncProj)+jPad]);
xlabel(ax2b, 'Junction position along preferred axis (px)');
ylabel(ax2b, '\DeltaActivity: preferred - anti-preferred (z-score)');
title(ax2b, 'Attentional modulation vs position');
box(ax2b, 'off');
hold(ax2b, 'off');

sgtitle(fig2, sprintf('Site %d (global %d)  |  Pref = %.0f°  |  \\pm%.0f° filter  |  Late window', ...
    iSite_local, RFrange(iSite_local), prefD, x_deg), ...
    'FontSize', 10, 'FontWeight', 'bold');


%% =========================================================================
%% Population analysis: position-activity correlations across all units
%% =========================================================================
%
%  For every unit with a valid preferred direction and normalisation
%  statistics, run the same quartet loop used for the single unit above.
%  Compute three Pearson r values per unit:
%    r_pref  : preferred-side target position vs preferred-side activity
%    r_anti  : anti-preferred-side target position vs anti-preferred activity
%    r_delta : junction position vs T-D modulation (pref - anti)
%
%  Population figure shows histograms of these r distributions with
%  one-sample t-test against zero annotated on each panel.
%
%  Uses the same x_deg and timeBin as the single-unit section above.

fprintf('\nRunning population analysis (%d sites)...\n', nSites);

% Normalised activity matrix for all sites [nSites x nStim]
muSpont_pop = double(SNR.muSpont(:));
sdSpont_pop = double(SNR.sdSpont(:));
rawAct_pop  = double(R3.meanAct(:, :, timeBin));
validNorm   = isfinite(muSpont_pop) & isfinite(sdSpont_pop) & (sdSpont_pop > 0);
act_pop     = nan(nSites, nStim);
act_pop(validNorm, :) = (rawAct_pop(validNorm, :) - muSpont_pop(validNorm)) ...
                        ./ sdSpont_pop(validNorm);

minKept = 5;   % minimum quartets for a reliable correlation

r_pref_pop  = nan(nSites, 1);
r_anti_pop  = nan(nSites, 1);
r_delta_pop = nan(nSites, 1);

for iSite = 1:nSites
    if ~validNorm(iSite) || ~isfinite(prefDeg(iSite)) || ~isDirLate(iSite), continue; end
    prefD_i = prefDeg(iSite);

    nK = 0;
    bProjP = nan(nQuartets, 1);
    bProjA = nan(nQuartets, 1);
    bActP  = nan(nQuartets, 1);
    bActA  = nan(nQuartets, 1);

    for q = 1:nQuartets
        sRef    = stimRef_q(q);
        tDir    = targetDir_q(q);
        angDiff = mod((tDir - prefD_i) + 180, 360) - 180;

        pairA = [sRef,   sRef + 4];
        pairB = [sRef+1, sRef + 5];

        if abs(angDiff) <= x_deg
            prefPair = pairA;  antipPair = pairB;
        elseif abs(angDiff) >= 180 - x_deg
            prefPair = pairB;  antipPair = pairA;
        else
            continue;
        end
        if any(prefPair > nStim) || any(antipPair > nStim), continue; end

        ap = mean(act_pop(iSite, prefPair),  'omitnan');
        aa = mean(act_pop(iSite, antipPair), 'omitnan');
        if ~isfinite(ap) || ~isfinite(aa), continue; end

        nK = nK + 1;
        bProjP(nK) = mean(projFig(iSite, prefPair));
        bProjA(nK) = mean(projFig(iSite, antipPair));
        bActP(nK)  = ap;
        bActA(nK)  = aa;
    end

    if nK < minKept, continue; end

    bProjP = bProjP(1:nK);  bProjA = bProjA(1:nK);
    bActP  = bActP(1:nK);   bActA  = bActA(1:nK);

    [r_pref_pop(iSite),  ~] = corr_rp(bProjP, bActP);
    [r_anti_pop(iSite),  ~] = corr_rp(bProjA, bActA);
    [r_delta_pop(iSite), ~] = corr_rp(0.5*(bProjP+bProjA), bActP-bActA);
end

nValid_pop = sum(isfinite(r_delta_pop));
fprintf('Population done: %d / %d sites with >= %d quartets.\n', nValid_pop, nSites, minKept);

%% --- Population figure ---
fig3 = figure('Color', 'w', ...
    'Name', sprintf('Population: position-activity r  |  \\pm%.0f° filter', x_deg), ...
    'NumberTitle', 'off', 'Position', [80 560 960 380]);

panelCfg = { ...
    r_pref_pop,  colBlue,            'Preferred: target position vs activity'; ...
    r_anti_pop,  colGray,            'Anti-preferred: target position vs activity'; ...
    r_delta_pop, [0.20 0.20 0.20],   'Junction position vs T-D modulation (pref - anti)'};

for pi = 1:3
    rv  = panelCfg{pi, 1};
    col = panelCfg{pi, 2};
    lbl = panelCfg{pi, 3};

    valid = rv(isfinite(rv));
    n_v   = numel(valid);
    m_v   = mean(valid);
    sem_v = std(valid) / sqrt(n_v);

    % One-sample t-test against zero
    if n_v >= 3
        t_v = m_v / max(sem_v, 1e-12);
        df  = n_v - 1;
        try; p_v = 2*(1 - tcdf(abs(t_v), df)); catch; p_v = 2*(1 - normcdf(abs(t_v))); end
    else
        p_v = NaN;
    end
    if p_v < 0.001, pstr = 'p < 0.001'; else, pstr = sprintf('p = %.3f', p_v); end

    ax3 = subplot(1, 3, pi, 'Parent', fig3);
    hold(ax3, 'on');

    histogram(ax3, valid, 'BinMethod', 'fd', ...
        'FaceColor', col, 'FaceAlpha', 0.65, 'EdgeColor', 'w', 'LineWidth', 0.5);

    ymax = max(ylim(ax3));

    % Zero reference line
    plot(ax3, [0 0], [0 ymax], 'k:', 'LineWidth', 1.2, 'HandleVisibility', 'off');

    % Mean ± SEM marker
    plot(ax3, [m_v - sem_v, m_v + sem_v], [ymax*0.91, ymax*0.91], '-', ...
        'Color', col*0.65, 'LineWidth', 2.2, 'HandleVisibility', 'off');
    plot(ax3, m_v, ymax*0.91, 'v', 'MarkerSize', 7, ...
        'MarkerFaceColor', col*0.65, 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');

    % Stats annotation
    text(ax3, 0.97, 0.97, sprintf('n = %d\nmean r = %.3f \\pm %.3f\n%s', n_v, m_v, sem_v, pstr), ...
        'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
        'FontSize', 8, 'Color', col * 0.65);

    xlim(ax3, [-1 1]);
    ylim(ax3, [0 ymax]);
    xlabel(ax3, 'Pearson r');
    ylabel(ax3, 'Number of units');
    title(ax3, lbl, 'FontSize', 9, 'FontWeight', 'bold');
    box(ax3, 'off');
    hold(ax3, 'off');
end

sgtitle(fig3, sprintf('Population position-activity correlations  |  \\pm%.0f° filter  |  Late window  |  %d units', ...
    x_deg, nValid_pop), 'FontSize', 10, 'FontWeight', 'bold');


%% =========================================================================
%% Local helper functions
%% =========================================================================

function afa_draw_bar(ax, anchor, u_axis, v_dir, barLen, halfW, faceCol, alpha)
% Draw a filled rectangle bar starting at anchor, extending barLen in v_dir.
% The bar is halfW wide in the u_axis direction.
if barLen <= 0, return; end
c1 = anchor - halfW * u_axis;
c2 = anchor + halfW * u_axis;
c3 = c2 + barLen * v_dir;
c4 = c1 + barLen * v_dir;
patch(ax, [c1(1) c2(1) c3(1) c4(1)], [c1(2) c2(2) c3(2) c4(2)], ...
    faceCol, 'EdgeColor', 'none', 'FaceAlpha', alpha, 'HandleVisibility', 'off');
end


function plot_regr(ax, x, y, col, lw)
% Linear regression line with shaded 95% confidence interval.
n = numel(x);
if n < 3, return; end
p_   = polyfit(x, y, 1);
xRng = max(x) - min(x);
xf   = linspace(min(x) - xRng*0.05, max(x) + xRng*0.05, 120)';
yf   = polyval(p_, xf);
res  = y - polyval(p_, x);
rmse = sqrt(sum(res.^2) / (n - 2));
xbar = mean(x);
se   = rmse * sqrt(1/n + (xf - xbar).^2 / sum((x - xbar).^2));
try; tcrit = tinv(0.975, n - 2); catch; tcrit = 1.96; end
patch(ax, [xf; flipud(xf)], [yf + tcrit*se; flipud(yf - tcrit*se)], ...
    col, 'FaceAlpha', 0.13, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(ax, xf, yf, '-', 'Color', col, 'LineWidth', lw, 'HandleVisibility', 'off');
end

function [rv, pv] = corr_rp(x, y)
% Pearson r and two-tailed p-value (no toolbox dependency).
n  = numel(x);
xc = x - mean(x);  yc = y - mean(y);
rv = sum(xc .* yc) / sqrt(sum(xc.^2) * sum(yc.^2));
tv = rv * sqrt((n - 2) / max(1 - rv^2, 1e-12));
try; pv = 2 * (1 - tcdf(abs(tv), n - 2)); catch; pv = 2*(1 - normcdf(abs(tv))); end
end

function draw_scale_bar(ax, anchor, u_axis, v_dir, barScale, halfW)
% Draw a labelled scale bar representing 1 SD of normalized activity.
len1SD = 1.0 * barScale;
c1 = anchor - halfW*1.5 * u_axis;
c2 = anchor + halfW*1.5 * u_axis;
c3 = c2 + len1SD * v_dir;
c4 = c1 + len1SD * v_dir;
patch(ax, [c1(1) c2(1) c3(1) c4(1)], [c1(2) c2(2) c3(2) c4(2)], ...
    [0 0 0], 'EdgeColor', 'none', 'FaceAlpha', 1.0, 'HandleVisibility', 'off');
topPt = anchor + len1SD * v_dir;
offset = 0.12 * halfW;
perpDir = [-v_dir(2), v_dir(1)] / max(norm([-v_dir(2), v_dir(1)]), 1e-9);
text(ax, topPt(1) + offset*perpDir(1), topPt(2) + offset*perpDir(2), '1 SD', ...
    'FontSize', 8, 'VerticalAlignment', 'middle', 'Color', [0.88 0.88 0.88]);
text(ax, anchor(1) + offset*perpDir(1), anchor(2) + offset*perpDir(2), '0', ...
    'FontSize', 8, 'VerticalAlignment', 'middle', 'Color', [0.88 0.88 0.88]);
end
