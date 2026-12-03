% Check_Figaro_Day3_AttentionModulation.m
%
% Assess whether Figaro day 3 can be included in the main analysis by comparing
% V1 attentional modulation (target vs. distractor, late window 300-500 ms)
% between days 1+2 (pooled) and day 3 alone.
%
% Also shows day 1 vs day 2 as a reference for normal inter-day consistency.
% If day 3 looks similar to the day1/day2 scatter, it can be included.
%
% NOTE: First run loads raw trial data for all 3 days and caches to
%   results/SNR_capsules_F_d12_daySplit_F.mat (meta.sessions = [1 2 3]).
%   Subsequent Compare_*_SessionResponses_3bin scripts that request sessions [1 2]
%   will rebuild their own [1 2] cache on next run (one-time, ~1-2 min).
%
% Run from Analysis_Capsules-main with paths set by startup.m / RUN_PIPELINE.m

cfg = config_thick_F();

%% ========== 1. Paths ==========
snrPath  = fullfile(cfg.matDir, 'SNR_capsules_F_d12.mat');
tallPath = fullfile(cfg.matDir, 'Tall_V1_lines_F.mat');
trialInfoPath = fullfile(cfg.dataRoot, 'Figaro', 'ObjAtt_lines_MUA_trials.mat');

assert(exist(snrPath,       'file') == 2, 'Missing: %s', snrPath);
assert(exist(tallPath,      'file') == 2, 'Missing: %s', tallPath);
assert(exist(trialInfoPath, 'file') == 2, 'Missing: %s', trialInfoPath);

%% ========== 2. Load Tall_V1 and pooled R_d12 ==========
fprintf('Loading Tall_V1_lines_F...\n');
S_tall  = load(tallPath, 'Tall_V1');
Tall_V1 = S_tall.Tall_V1;

fprintf('Loading SNR_capsules_F_d12 (pooled days 1+2)...\n');
R_d12 = load_capsules_struct_exclusion_aware(snrPath, "F", 'cfg', cfg);

%% ========== 3. SNR and site selection ==========
fprintf('Computing per-site SNR...\n');
SNR = compute_snr_per_color_sites(R_d12, Tall_V1, (1:512).', 'Verbose', false);
SNRmat  = [SNR.yellowEarly(1:512), SNR.yellowLate(1:512), ...
           SNR.purpleEarly(1:512), SNR.purpleLate(1:512)];
bestSNR = max(SNRmat, [], 2, 'omitnan');

SNRthr   = 0.7;
keepMask = false(512, 1);
keepIdx  = find(isfinite(bestSNR) & bestSNR > SNRthr);
keepMask(keepIdx) = true;
fprintf('Responsive V1 sites (bestSNR > %.2f): %d / 512\n', SNRthr, numel(keepIdx));

%% ========== 4. Verify day 3 exists in col 10 ==========
fprintf('\nChecking day values in Figaro ALLMAT column 10...\n');
m2_check = matfile(trialInfoPath);
ALLMAT_check = m2_check.ALLMAT;
dayVals = unique(ALLMAT_check(:, 10));
dayVals = dayVals(isfinite(dayVals) & dayVals > 0);
fprintf('Unique day values found: %s\n', mat2str(dayVals(:).'));

% Trial counts per day (all trials, not just correct)
for d = dayVals(:).'
    nD = sum(ALLMAT_check(:,10) == d);
    nCorr = sum(ALLMAT_check(:,10) == d & ALLMAT_check(:,9) == 1);
    fprintf('  Day %d: %d trials total, %d correct (%.0f%%)\n', d, nD, nCorr, 100*nCorr/nD);
end
clear ALLMAT_check m2_check;

if ~ismember(3, dayVals)
    error('Day 3 not found in Figaro ALLMAT column 10. Available days: %s', mat2str(dayVals(:).'));
end

%% ========== 5. Load per-day splits (days 1, 2, 3 in one pass) ==========
fprintf('\nLoading per-day splits (days 1, 2, 3) â€” may take a few minutes on first run...\n');
dayOpts = {'dayCol', 10, 'onlyCorrect', true, 'correctCol', 9, 'correctVal', 1, ...
           'chunkTrials', 200, 'expectedMaxStim', 384, 'useCache', true, 'cfg', cfg};

[Split, ~] = load_capsules_day_split(snrPath, "F", 'sessions', [1 2 3], dayOpts{:});

fprintf('\nCorrect trial counts per day (across 384 stimuli):\n');
for d = 1:3
    n = double(Split(d).nTrials);
    fprintf('  Day %d: total=%d, mean/stim=%.1f, min/stim=%d\n', ...
        d, sum(n), mean(n), min(n));
end

%% ========== 6. Build per-day DATA structs ==========
timeWin = double(R_d12.timeWindows);

R_day = cell(3, 1);
for d = 1:3
    R_day{d} = struct( ...
        'meanAct',    double(Split(d).meanAct), ...
        'meanSqAct',  double(Split(d).meanSqAct), ...
        'nTrials',    double(Split(d).nTrials(:)).', ...  % row vector [1x384]
        'timeWindows', timeWin);
end

%% ========== 7. Compute attention modulation ==========
fprintf('\nComputing attention modulation (late window, 300-500 ms)...\n');
amOpts = struct('timeIdx', 3, 'excludeOverlap', true, 'verbose', false, ...
                'v1Sites', (1:512).');

% Days 1+2 pooled (from the exclusion-aware loaded R_d12)
OUT_d12 = attention_modulation_V1_3bin(R_d12, Tall_V1, SNR, amOpts);

% Individual days
OUT_day = cell(3, 1);
for d = 1:3
    OUT_day{d} = attention_modulation_V1_3bin(R_day{d}, Tall_V1, SNR, amOpts);
    nFin = nnz(isfinite(OUT_day{d}.index) & keepMask);
    fprintf('  Day %d: responsive sites with finite AM = %d / %d\n', d, nFin, numel(keepIdx));
end

%% ========== 8. Extract AM arrays and define high-AM set ==========
AM_d12 = double(OUT_d12.index(1:512));
AM_d1  = double(OUT_day{1}.index(1:512));
AM_d2  = double(OUT_day{2}.index(1:512));
AM_d3  = double(OUT_day{3}.index(1:512));

% High-AM: responsive sites AND top 50% AM in days 1+2 pooled
AM_resp = AM_d12;
AM_resp(~keepMask) = NaN;
highAMthr  = median(AM_resp(isfinite(AM_resp)), 'omitnan');
highAMmask = keepMask & isfinite(AM_d12) & (AM_d12 >= highAMthr);
fprintf('\nHigh-AM sites (top 50%% of responsive, AM >= %.3f): %d / %d\n', ...
    highAMthr, nnz(highAMmask), numel(keepIdx));

%% ========== 9. Print summary stats ==========
fprintf('\n--- Summary: AM index medians (responsive sites only) ---\n');
fprintf('Days 1+2 pooled:  %.4f\n', median(AM_d12(keepMask & isfinite(AM_d12))));
fprintf('Day 1:            %.4f\n', median(AM_d1(keepMask & isfinite(AM_d1))));
fprintf('Day 2:            %.4f\n', median(AM_d2(keepMask & isfinite(AM_d2))));
fprintf('Day 3:            %.4f\n', median(AM_d3(keepMask & isfinite(AM_d3))));

%% ========== 10. Build figure ==========
fig = figure('Color', 'w', ...
    'Name', 'Figaro Day 3 â€” Attention Modulation Check', ...
    'Position', [50 50 1500 950]);
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% ---- A: Day 1 vs Day 2 (reference for inter-day consistency) ----
ax1 = nexttile;
scatter_am_panel(ax1, AM_d1, AM_d2, keepMask, highAMmask, ...
    'Day 1 AM index', 'Day 2 AM index', 'Day 1 vs Day 2  [reference]');

% ---- B: Days 1+2 vs Day 3 (the test) ----
ax2 = nexttile;
scatter_am_panel(ax2, AM_d12, AM_d3, keepMask, highAMmask, ...
    'Days 1+2 AM index', 'Day 3 AM index', 'Days 1+2 (pooled) vs Day 3  [test]');

% ---- C: Day 1 vs Day 3 ----
ax3 = nexttile;
scatter_am_panel(ax3, AM_d1, AM_d3, keepMask, highAMmask, ...
    'Day 1 AM index', 'Day 3 AM index', 'Day 1 vs Day 3');

% ---- D: Sorted bar: high-AM channels ranked by d12, shown on d3 ----
ax4 = nexttile;
[AM_sorted_d12, sortIdx4] = sort(AM_d12(highAMmask), 'descend');
highSites = find(highAMmask);
sitesSorted = highSites(sortIdx4);
AM_sorted_d3  = AM_d3(sitesSorted);
nHigh = numel(sitesSorted);
hold(ax4, 'on');
bar(ax4, 1:nHigh, AM_sorted_d12, 'FaceColor', [0.20 0.45 0.85], ...
    'EdgeColor', 'none', 'FaceAlpha', 0.75);
plot(ax4, 1:nHigh, AM_sorted_d3, 'r.', 'MarkerSize', 8);
yline(ax4, 0, 'k--', 'LineWidth', 0.8);
xlabel(ax4, sprintf('Channels sorted by d1+2 AM  (n=%d)', nHigh));
ylabel(ax4, 'AM index  (late window)');
title(ax4, 'High-AM channels: days 1+2 (blue) vs day 3 (red)');
legend(ax4, {'Days 1+2', 'Day 3'}, 'Location', 'northeast', 'Box', 'off');
grid(ax4, 'on');

% ---- E: AM distributions, responsive sites, d12 vs d3 ----
ax5 = nexttile;
hold(ax5, 'on');
v12 = AM_d12(keepMask & isfinite(AM_d12));
v3  = AM_d3(keepMask  & isfinite(AM_d3));
allV = [v12; v3];
edges5 = linspace(min(allV)-0.1, max(allV)+0.1, 35);
histogram(ax5, v12, edges5, 'FaceColor', [0.20 0.45 0.85], 'FaceAlpha', 0.65, 'EdgeColor', 'none');
histogram(ax5, v3,  edges5, 'FaceColor', [0.85 0.20 0.20], 'FaceAlpha', 0.65, 'EdgeColor', 'none');
xline(ax5, 0, 'k--', 'LineWidth', 0.8);
xlabel(ax5, 'AM index  (300-500 ms)');
ylabel(ax5, 'N channels');
title(ax5, 'AM distribution â€” responsive V1 sites');
legend(ax5, {sprintf('Days 1+2  (n=%d)', numel(v12)), ...
             sprintf('Day 3  (n=%d)', numel(v3))}, ...
    'Box', 'off', 'Location', 'best');
grid(ax5, 'on');
if numel(v12) > 1 && numel(v3) > 1
    [~, p_ks] = kstest2(v12, v3);
    text(ax5, 0.97, 0.97, sprintf('KS p=%.3f', p_ks), ...
        'Units', 'normalized', 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'top', 'FontSize', 9);
end

% ---- F: Per-day box chart for high-AM sites ----
ax6 = nexttile;
hold(ax6, 'on');
days_am = {AM_d1(highAMmask & isfinite(AM_d1)), ...
           AM_d2(highAMmask & isfinite(AM_d2)), ...
           AM_d3(highAMmask & isfinite(AM_d3))};
dayColors = [0.35 0.62 0.90; 0.20 0.45 0.85; 0.85 0.30 0.25];
dayLabels = {'Day 1', 'Day 2', 'Day 3'};
for d = 1:3
    v = days_am{d};
    if isempty(v), continue; end
    try
        boxchart(ax6, repmat(d, numel(v), 1), v, ...
            'BoxFaceColor', dayColors(d,:), ...
            'MarkerStyle', '.', 'MarkerColor', dayColors(d,:) * 0.75);
    catch
        % Fallback if boxchart unavailable: scatter + median line
        jitter = 0.15 * (rand(numel(v), 1) - 0.5);
        scatter(ax6, repmat(d, numel(v), 1) + jitter, v, 12, ...
            dayColors(d,:), 'filled', 'MarkerFaceAlpha', 0.4);
        line(ax6, [d-0.25 d+0.25], [median(v) median(v)], ...
            'Color', dayColors(d,:) * 0.6, 'LineWidth', 2);
    end
end
yline(ax6, 0, 'k--', 'LineWidth', 0.8);
xticks(ax6, 1:3);
xticklabels(ax6, dayLabels);
ylabel(ax6, 'AM index  (late window)');
title(ax6, sprintf('High-AM sites per day  (n=%d sites)', nnz(highAMmask)));
grid(ax6, 'on');

% ---- Super-title ----
title(tl, sprintf( ...
    ['Figaro Day 3 Quality Check â€” V1 attentional modulation (300-500 ms)\n' ...
     'SNR thr=%.2f  |  %d responsive sites  |  ' ...
     'high-AM = top 50%% (AM \x2265 %.3f, n=%d sites)'], ...
    SNRthr, numel(keepIdx), highAMthr, nnz(highAMmask)), ...
    'FontSize', 11, 'FontWeight', 'bold');

%% ========== 11. Save ==========
outFig = fullfile(cfg.resultsDir, 'Figaro_Day3_AttentionCheck.pdf');
try
    exportgraphics(fig, outFig, 'ContentType', 'vector');
    fprintf('\nFigure saved to:\n  %s\n', outFig);
catch ME
    warning('exportgraphics failed (%s). Use File > Save As to save manually.', ME.message);
end

%% ========== Local helper functions ==========

function scatter_am_panel(ax, x, y, keepMask, highAMmask, xlbl, ylbl, ttl)
hold(ax, 'on');

% All responsive sites (gray)
mk = keepMask & isfinite(x) & isfinite(y);
scatter(ax, x(mk), y(mk), 18, [0.75 0.75 0.75], 'filled', 'MarkerFaceAlpha', 0.55);

% High-AM sites (blue)
mh = highAMmask & isfinite(x) & isfinite(y);
scatter(ax, x(mh), y(mh), 28, [0.20 0.45 0.85], 'filled', 'MarkerFaceAlpha', 0.90);

% Unity line and zero-crosshairs
allV = [x(mk); y(mk)];
lims = local_finite_lims(allV);
if all(isfinite(lims)) && diff(lims) > 0
    pad  = 0.08 * diff(lims);
    lims2 = [lims(1)-pad, lims(2)+pad];
    xlim(ax, lims2);
    ylim(ax, lims2);
    line(ax, lims2, lims2, 'Color', [0.4 0.4 0.4], 'LineStyle', '--', 'LineWidth', 0.8);
end
xline(ax, 0, 'Color', [0.6 0.6 0.6], 'LineStyle', ':', 'LineWidth', 0.8);
yline(ax, 0, 'Color', [0.6 0.6 0.6], 'LineStyle', ':', 'LineWidth', 0.8);

% Correlation stats (Spearman)
nAll  = nnz(mk);
nHigh = nnz(mh);
txt = '';
if nAll > 2
    [rA, pA] = corr(x(mk), y(mk), 'Type', 'Spearman');
    txt = sprintf('All resp: r=%.2f (p=%.3f, n=%d)', rA, pA, nAll);
end
if nHigh > 2
    [rH, pH] = corr(x(mh), y(mh), 'Type', 'Spearman');
    txt = sprintf('%s\nHigh-AM:  r=%.2f (p=%.3f, n=%d)', txt, rH, pH, nHigh);
end
if ~isempty(txt)
    text(ax, 0.04, 0.98, strtrim(txt), ...
        'Units', 'normalized', 'VerticalAlignment', 'top', ...
        'FontSize', 8, 'BackgroundColor', [1 1 1 0.75]);
end

xlabel(ax, xlbl);
ylabel(ax, ylbl);
title(ax, ttl);
legend(ax, {'responsive', 'high-AM'}, ...
    'Box', 'off', 'Location', 'southeast', 'FontSize', 8);
grid(ax, 'on');
axis(ax, 'square');
end

function lims = local_finite_lims(x)
x = x(isfinite(x));
if isempty(x)
    lims = [-1 1];
else
    lims = [min(x), max(x)];
end
end
