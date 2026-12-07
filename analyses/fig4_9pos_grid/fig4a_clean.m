%% fig4a_clean.m
% Flat alternative to the Fig. 4a surface. Left: time x position map of the
% V1 modulation (attended - distractor). Right, on the same position axis:
% mean modulation in WIN per position, mean +- SEM across channels, with
% positions that differ from 0 marked (Wilcoxon signed-rank across channels,
% Holm-corrected over the 9 positions). Shading marks the object positions
% (P2-P4 attended, P6-P8 distractor).
%
% Same data and selection as fig4a_surface.m (CHAN_SET='all', SNR >= 2), but
% channels are pooled directly (POOL='channel') so that the map and the
% per-channel statistics use the same weights. The correlation with the
% array-pooled version (Paolo's) is printed.
%
% Inputs (workspace, optional): MONKEY, SNR_TH, WIN, OUT_DIR
% Needs: fig4_build_cache.m output

if ~exist('MONKEY', 'var'),  MONKEY = 'N'; end
if ~exist('SNR_TH', 'var'),  SNR_TH = 2; end
if ~exist('WIN', 'var'),     WIN = [200 500]; end
if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
CODE_DIR = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\';
T_PLOT = [-100 500];
SMOOTH_MS = 40;         % gaussian, along time, display only
CLIM = 0.12;
COL_ATT = [46 184 84] / 255;
COL_DIS = [140 71 184] / 255;
GREY = [200 200 200] / 255;
POS_NAMES = {'bg', 'border', 'centre', 'border', 'gap', 'border', 'centre', 'border', 'bg'};

C = load(fullfile(OUT_DIR, sprintf('fig4_cache_%s_9pos.mat', MONKEY)));
tb = double(C.tb(:))';
nPos = numel(C.positions);
good = C.SNR_day >= SNR_TH;
tested = all(C.nTrials > 0, 3);

modMap = nan(nPos, numel(tb));
chanMod = cell(1, nPos);
nChan = zeros(1, nPos);
for p = 1:nPos
    rows = good & ismember(C.chanArray, C.arrays(tested(:, p)));
    X = double(squeeze(C.chanMean(rows, p, :, :)));             % chan x fg x t
    m = squeeze(X(:, 2, :) - X(:, 1, :));
    m = m - mean(m(:, tb < 0), 2);
    modMap(p, :) = smoothdata(mean(m, 1), 2, 'gaussian', SMOOTH_MS);
    chanMod{p} = mean(m(:, tb >= WIN(1) & tb <= WIN(2)), 2);
    nChan(p) = sum(rows);
end
mu = cellfun(@mean, chanMod);
se = cellfun(@(x) std(x) / sqrt(numel(x)), chanMod);
pv = cellfun(@signrank, chanMod);
[~, ord] = sort(pv);                                            % Holm
pHolm = zeros(size(pv));
pHolm(ord) = min(1, cummax((nPos - (1:nPos) + 1) .* pv(ord)));

fprintf('\nFig. 4a clean  monkey %s  SNR>=%g  window %d-%d ms (channel-pooled)\n', MONKEY, SNR_TH, WIN);
fprintf('  pos | chans | mod mean +- SEM   | p (Holm)\n');
for p = 1:nPos
    fprintf('  %3d | %5d | %+.3f +- %.3f   | %.2g\n', p, nChan(p), mu(p), se(p), pHolm(p));
end
f = fullfile(OUT_DIR, sprintf('fig4a_surface_%s_all_array.mat', MONKEY));
if isfile(f)
    A = load(f);
    inW = A.tb >= WIN(1) & A.tb <= WIN(2);
    fprintf('  r with array-pooled (Paolo) window means: %.2f\n', corr(mean(A.modu(:, inW), 2), mu(:)));
end

% --- figure ---
cm = load([CODE_DIR 'cmap_3d.mat']);
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 12 6.5]);
tKeep = tb >= T_PLOT(1) & tb <= T_PLOT(2);

ax1 = axes(fig, 'Position', [0.09 0.15 0.54 0.66]);
imagesc(ax1, tb(tKeep), 1:nPos, modMap(:, tKeep));
colormap(ax1, cm.cmap_3d); clim(ax1, [-CLIM CLIM]);
hold(ax1, 'on');
xline(ax1, 0, '--', 'Color', [.4 .4 .4], 'LineWidth', 0.5);
for yb = [1.5 4.5 5.5 8.5]
    yline(ax1, yb, 'Color', [.5 .5 .5], 'LineWidth', 0.5);
end
set(ax1, 'YDir', 'reverse', 'YTick', 1:nPos, 'YTickLabel', compose('P%d', 1:nPos), ...
    'XTick', -100:100:500, 'TickDir', 'out', 'Box', 'off', 'FontName', 'Arial', 'FontSize', 7, 'LineWidth', 0.5);
xlabel(ax1, 'Time (ms)', 'FontSize', 8);
cb = colorbar(ax1, 'northoutside');
cb.Ticks = [-0.1 0 0.1];
set(cb, 'FontName', 'Arial', 'FontSize', 7, 'TickDirection', 'out', 'LineWidth', 0.5);
ax1.Position = [0.09 0.15 0.54 0.66];               % colorbar must not shrink the map
cb.Position = [0.46 0.86 0.17 0.03];
cb.Label.String = 'Modulation';
cb.Label.FontSize = 7;

ax2 = axes(fig, 'Position', [0.68 0.15 0.22 0.66]);
hold(ax2, 'on');
patch(ax2, [-1 1 1 -1], [1.5 1.5 4.5 4.5], COL_ATT, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
patch(ax2, [-1 1 1 -1], [5.5 5.5 8.5 8.5], COL_DIS, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
xline(ax2, 0, 'Color', GREY, 'LineWidth', 0.5);
plot(ax2, mu, 1:nPos, '-', 'Color', [.3 .3 .3], 'LineWidth', 1);
for p = 1:nPos
    c = COL_ATT; if mu(p) < 0, c = COL_DIS; end
    plot(ax2, mu(p) + se(p) * [-1 1], [p p], 'Color', c, 'LineWidth', 1.5);
    plot(ax2, mu(p), p, 'o', 'MarkerSize', 4, 'MarkerFaceColor', c, 'MarkerEdgeColor', 'none');
    if pHolm(p) < 0.05
        s = '*'; if pHolm(p) < 0.01, s = '**'; end; if pHolm(p) < 0.001, s = '***'; end
        text(ax2, mu(p) + sign(mu(p)) * (se(p) + 0.006), p, s, 'FontSize', 7, ...
            'HorizontalAlignment', ifelse(mu(p) > 0, 'left', 'right'), 'VerticalAlignment', 'middle');
    end
end
xl = max(abs(mu) + se) * 1.5;
set(ax2, 'YDir', 'reverse', 'YLim', [0.5 nPos + 0.5], 'XLim', [-xl xl], 'YTick', 1:nPos, ...
    'YTickLabel', POS_NAMES, 'YAxisLocation', 'right', 'TickDir', 'out', 'Box', 'off', ...
    'FontName', 'Arial', 'FontSize', 7, 'LineWidth', 0.5);
xlabel(ax2, sprintf('Modulation %d-%d ms', WIN), 'FontSize', 8);
text(ax1, 0, 1.115, sprintf('Monkey %s, n = %d-%d sites', MONKEY, min(nChan), max(nChan)), ...
    'Units', 'normalized', 'FontSize', 8, 'VerticalAlignment', 'middle');
set(fig, 'Renderer', 'painters');

tag = sprintf('fig4a_clean_%s', MONKEY);
exportgraphics(fig, fullfile(OUT_DIR, [tag '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(OUT_DIR, [tag '.png']), 'Resolution', 300);
save(fullfile(OUT_DIR, [tag '.mat']), 'modMap', 'mu', 'se', 'pv', 'pHolm', 'nChan', 'tb', 'WIN', 'SNR_TH');
fprintf('  saved %s.{pdf,png,mat}\n', fullfile(OUT_DIR, tag));

function out = ifelse(c, a, b)
if c, out = a; else, out = b; end
end
