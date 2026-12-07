%% fig4a_matched.m
% Fig. 4a, strictly matched: the same sites, at the same RF location, seeing
% the same images at every position. Only arrays tested at all 9 positions
% are used, and within each array only the object configurations (class x
% rotation) that were shown, with correct trials in both attention
% conditions, at all 9 positions. Per site the trace is averaged within each
% configuration first and then across configurations, so every position has
% the same configurations with equal weight.
%
% Compared with fig4a_clean.m (all arrays, channel-pooled): the matched
% profile, the same arrays without matching, and each array on its own.
% Statistics: Wilcoxon signed-rank across sites per position, Holm-corrected
% over the 9 positions (as fig4a_clean.m).
%
% Inputs (workspace, optional): MONKEY, SNR_TH, WIN, OUT_DIR
% Needs: raw normMUA (reads only the matched arrays), fig4a_clean_<MONKEY>.mat

if ~exist('MONKEY', 'var'),  MONKEY = 'N'; end
if ~exist('SNR_TH', 'var'),  SNR_TH = 2; end
if ~exist('WIN', 'var'),     WIN = [200 500]; end
if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
DATA_ROOT = '\\vs03\vs03-vandc-2\Object_attention\Shapes\';
CODE_DIR = [DATA_ROOT '_code\'];
SMOOTH_MS = 40;
CLIM = 0.12;
COL_ATT = [46 184 84] / 255;
COL_DIS = [140 71 184] / 255;
REF = [200 200 200] / 255;
POS_NAMES = {'Background', 'Border', 'Centre', 'Border', 'Gap', 'Border', 'Centre', 'Border', 'Background'};
nPos = 9;

if MONKEY == 'N', task = 'Shapes_nat_9pos4'; else, task = 'nat_9pos4'; end
base = [DATA_ROOT 'monkey' MONKEY '\ObjAtt_' task];
cacheFile = fullfile(OUT_DIR, sprintf('fig4a_matched_cache_%s.mat', MONKEY));

if isfile(cacheFile)
    load(cacheFile);
else
    m_trials = matfile([base '_MUA_trials.mat']);
    ALLMAT = m_trials.ALLMAT;              % [trial array cones fg class angle cc pos correct day]
    m_norm = matfile([base '_normMUA.mat']);
    SNR_day = min(m_norm.SNR, [], 2);
    sz = size(m_norm, 'normMUA');
    tb = m_trials.tb; tb = double(tb(1:sz(3)));
    ok = ALLMAT(:, 9) == 1 & ALLMAT(:, 2) <= 8;

    % configurations per array, and which are complete (all positions x both fg)
    arrays = unique(ALLMAT(ok, 2))';
    cfgAll = {}; useArr = [];
    fprintf('\nmonkey %s, configurations (class, rotation) per array\n', MONKEY);
    for a = arrays
        A = ALLMAT(ok & ALLMAT(:, 2) == a, :);
        [cfg, ~, ic] = unique(round(A(:, [5 6]) * 100) / 100, 'rows');
        full = false(size(cfg, 1), 1);
        for c = 1:size(cfg, 1)
            n = accumarray([A(ic == c, 8), A(ic == c, 4)], 1, [nPos 2]);
            full(c) = all(n(:) > 0);
            fprintf('  array %d  class %d  rot %6.1f : positions %-20s complete %d  (trials %d)\n', a, cfg(c, 1), ...
                cfg(c, 2), mat2str(find(any(n, 2))'), full(c), sum(ic == c));
        end
        if any(full)
            useArr(end + 1) = a; %#ok<SAGROW>
            cfgAll{end + 1} = cfg(full, :); %#ok<SAGROW>
        end
    end

    % per channel: mean within configuration, then across configurations
    % (matched) and over all trials of the same arrays (unmatched)
    nT = numel(tb);
    match = nan(64 * numel(useArr), nPos, 2, nT, 'single');
    unmatch = match;
    chanArray = zeros(64 * numel(useArr), 1); chanIdx = chanArray;
    nTrM = zeros(numel(useArr), nPos, 2); nCfg = zeros(1, numel(useArr));
    for ai = 1:numel(useArr)
        a = useArr(ai);
        chans = (64 * (a - 1) + 1):(64 * a);
        rows = (64 * (ai - 1) + 1):(64 * ai);
        chanArray(rows) = a; chanIdx(rows) = chans;
        X = m_norm.normMUA(chans(1):chans(end), :, :);
        cfg = cfgAll{ai}; nCfg(ai) = size(cfg, 1);
        isA = ok & ALLMAT(:, 2) == a;
        key = round(ALLMAT(:, [5 6]) * 100) / 100;
        for p = 1:nPos
            for fg = 1:2
                f = isA & ALLMAT(:, 8) == p & ALLMAT(:, 4) == fg;
                unmatch(rows, p, fg, :) = reshape(mean(X(:, f, :), 2, 'omitnan'), 64, 1, 1, nT);
                acc = zeros(64, nT);
                for c = 1:size(cfg, 1)
                    fc = f & key(:, 1) == cfg(c, 1) & key(:, 2) == cfg(c, 2);
                    acc = acc + squeeze(mean(X(:, fc, :), 2, 'omitnan'));
                    nTrM(ai, p, fg) = nTrM(ai, p, fg) + sum(fc);
                end
                match(rows, p, fg, :) = reshape(acc / size(cfg, 1), 64, 1, 1, nT);
            end
        end
        clear X
        fprintf('  array %d: %d complete configurations\n', a, nCfg(ai));
    end
    SNR_day = SNR_day(chanIdx);
    save(cacheFile, 'match', 'unmatch', 'chanArray', 'chanIdx', 'SNR_day', 'useArr', 'cfgAll', ...
        'nTrM', 'nCfg', 'tb');
end

% --- modulation per site ---
good = SNR_day >= SNR_TH;
inW = tb >= WIN(1) & tb <= WIN(2);
modOf = @(S) baseSub(squeeze(S(good, :, 2, :) - S(good, :, 1, :)), tb);   % site x pos x t
Mm = modOf(match);
Mu = modOf(unmatch);
arr = chanArray(good);
siteM = mean(Mm(:, :, inW), 3);                 % site x pos
siteU = mean(Mu(:, :, inW), 3);
nS = size(siteM, 1);
[muM, seM, pM] = profileStats(siteM);
[muU, seU] = profileStats(siteU);
C = load(fullfile(OUT_DIR, sprintf('fig4a_clean_%s.mat', MONKEY)));

fprintf('\nFig. 4a strictly matched  monkey %s  arrays %s  SNR>=%g  %d sites  window %d-%d ms\n', ...
    MONKEY, mat2str(useArr), SNR_TH, nS, WIN);
fprintf('  configurations per array: %s; matched trials per position (att/dist) %d-%d / %d-%d\n', ...
    mat2str(nCfg), min(sum(nTrM(:, :, 2), 1)), max(sum(nTrM(:, :, 2), 1)), ...
    min(sum(nTrM(:, :, 1), 1)), max(sum(nTrM(:, :, 1), 1)));
fprintf('  pos | matched mean +- SEM  p(Holm) | same arrays unmatched | all arrays (fig4a_clean)\n');
for p = 1:nPos
    fprintf('  %3d | %+.3f +- %.3f  %8.2g | %+.3f             | %+.3f (n=%d)\n', p, muM(p), seM(p), pM(p), ...
        muU(p), C.mu(p), C.nChan(p));
end
fprintf('  r(matched, all arrays) = %.2f\n', corr(muM(:), C.mu(:)));
for a = unique(arr)'
    fprintf('  array %d (%d sites): %s\n', a, sum(arr == a), mat2str(mean(siteM(arr == a, :), 1), 2));
end

% --- figure ---
cm = load([CODE_DIR 'cmap_3d.mat']);
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 7.8], ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', 6, ...
    'DefaultTextFontSize', 6, 'DefaultAxesLineWidth', 0.5, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
tK = tb >= -100 & tb <= 500;

ax1 = axes(fig, 'Units', 'centimeters', 'Position', [1.2 1.9 5.2 4.6]);
imagesc(ax1, tb(tK), 1:nPos, smoothdata(squeeze(mean(Mm(:, :, tK), 1)), 2, 'gaussian', SMOOTH_MS));
colormap(ax1, cm.cmap_3d); clim(ax1, [-CLIM CLIM]); hold(ax1, 'on');
xline(ax1, 0, ':', 'Color', [.3 .3 .3]);
for yb = [1.5 4.5 5.5 8.5], yline(ax1, yb, 'Color', 'w', 'LineWidth', 0.75); end
set(ax1, 'YDir', 'reverse', 'YTick', 1:nPos, 'XTick', 0:200:400, 'TickLength', [0.015 0.015]);
xlabel(ax1, 'Time (ms)'); ylabel(ax1, 'RF position');
title(ax1, sprintf('Strictly matched (n = %d sites, arrays %s)', nS, strjoin(string(useArr), ' + ')), ...
    'FontWeight', 'normal', 'FontSize', 6);
cb = colorbar(ax1, 'southoutside'); cb.Units = 'centimeters';
cb.Position = [3.4 0.45 3.0 0.12]; cb.Ticks = [-0.1 0 0.1]; cb.TickDirection = 'out';
ax1.Position = [1.2 1.9 5.2 4.6];
text(ax1, 0.06, -0.255, 'Modulation', 'Units', 'normalized', 'HorizontalAlignment', 'left', 'FontSize', 6);

ax2 = axes(fig, 'Units', 'centimeters', 'Position', [7.6 1.9 3.2 4.6]);
hold(ax2, 'on');
xl = 0.25;
patch(ax2, [-xl xl xl -xl], [1.5 1.5 4.5 4.5], COL_ATT, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
patch(ax2, [-xl xl xl -xl], [5.5 5.5 8.5 8.5], COL_DIS, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
xline(ax2, 0, 'Color', REF);
hAll = plot(ax2, C.mu, 1:nPos, '-', 'Color', [.6 .6 .6], 'LineWidth', 0.75);
hU = plot(ax2, muU, 1:nPos, '--', 'Color', [.3 .3 .3], 'LineWidth', 0.75);
for p = 1:nPos
    plot(ax2, muM(p) + seM(p) * [-1 1], [p p], 'k', 'LineWidth', 1);
end
hM = plot(ax2, muM, 1:nPos, 'k-o', 'LineWidth', 1, 'MarkerSize', 3, 'MarkerFaceColor', 'k');
for p = 1:nPos
    s = stars(pM(p));
    if ~isempty(s)
        text(ax2, muM(p) + sign(muM(p)) * (seM(p) + 0.01), p + 0.12, s, 'HorizontalAlignment', ...
            ifelse(muM(p) > 0, 'left', 'right'), 'VerticalAlignment', 'middle');
    end
end
set(ax2, 'YDir', 'reverse', 'YLim', [0.5 nPos + 0.5], 'XLim', [-xl xl], 'YTick', 1:nPos, ...
    'YTickLabel', compose('%d  %s', (1:nPos)', string(POS_NAMES')), 'YAxisLocation', 'right', 'XTick', [-0.2 0 0.2]);
xlabel(ax2, sprintf('Modulation (%d-%d ms)', WIN));
legend(ax2, [hM hU hAll], {sprintf('Matched (n = %d)', nS), 'Same arrays, unmatched', ...
    sprintf('All arrays (n = %d-%d)', min(C.nChan), max(C.nChan))}, 'Box', 'off', 'FontSize', 5, ...
    'Units', 'centimeters', 'Position', [7.4 6.6 3 0.8]);

ax3 = axes(fig, 'Units', 'centimeters', 'Position', [13.1 1.9 2.4 4.6]);
hold(ax3, 'on');
xline(ax3, 0, 'Color', REF);
ua = unique(arr)';
cols = [0.2 0.45 0.8; 0.85 0.45 0.1; 0.3 0.3 0.3; 0.6 0.2 0.6];
for k = 1:numel(ua)
    [mu_, se_] = profileStats(siteM(arr == ua(k), :));
    for p = 1:nPos, plot(ax3, mu_(p) + se_(p) * [-1 1], [p p], 'Color', cols(k, :), 'LineWidth', 0.75); end
    hA(k) = plot(ax3, mu_, 1:nPos, '-o', 'Color', cols(k, :), 'MarkerSize', 2.5, ...
        'MarkerFaceColor', cols(k, :), 'LineWidth', 0.75); %#ok<SAGROW>
end
set(ax3, 'YDir', 'reverse', 'YLim', [0.5 nPos + 0.5], 'XLim', [-xl xl], 'YTick', 1:nPos, 'XTick', [-0.2 0 0.2]);
xlabel(ax3, 'Modulation');
legend(ax3, hA, compose('Array %d (n = %d)', [ua; arrayfun(@(a) sum(arr == a), ua)]'), 'Box', 'off', ...
    'FontSize', 5, 'Units', 'centimeters', 'Position', [13.0 6.6 2.5 0.6]);
title(ax3, 'Per array, matched', 'FontWeight', 'normal', 'FontSize', 6, 'Units', 'normalized', 'Position', [0.5 1.17]);
set(fig, 'Renderer', 'painters');

tag = sprintf('fig4a_matched_%s', MONKEY);
exportgraphics(fig, fullfile(OUT_DIR, [tag '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(OUT_DIR, [tag '.png']), 'Resolution', 300);
save(fullfile(OUT_DIR, [tag '.mat']), 'muM', 'seM', 'pM', 'muU', 'seU', 'siteM', 'siteU', 'arr', 'useArr', ...
    'nCfg', 'nTrM', 'tb', 'WIN', 'SNR_TH');
fprintf('  saved %s.{pdf,png,mat}\n', fullfile(OUT_DIR, tag));

function M = baseSub(M, tb)
M = M - mean(M(:, :, tb < 0), 3);
end

function [mu, se, pHolm] = profileStats(S)
mu = mean(S, 1);
se = std(S, 0, 1) / sqrt(size(S, 1));
pv = arrayfun(@(p) signrank(S(:, p)), 1:size(S, 2));
[~, ord] = sort(pv);
k = numel(pv);
pHolm = zeros(size(pv));
pHolm(ord) = min(1, cummax((k - (1:k) + 1) .* pv(ord)));
end

function s = stars(p)
s = '';
if p < 0.05, s = '*'; end
if p < 0.01, s = '**'; end
if p < 0.001, s = '***'; end
end

function out = ifelse(c, a, b)
if c, out = a; else, out = b; end
end
