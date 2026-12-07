%% fig4_snr_hist.m
% SNR distribution of all sites per area and monkey, for the datasets of
% Fig. 4. SNR = min over recording days (the value the thresholds are applied
% to). Light bars: all channels of the area; dark bars: the arrays that enter
% the panel (a: arrays with trials in nat_9pos4; b: the targeted grid array;
% c, d: all V4 / IT arrays). Dashed lines: SNR 2 and 5.
%
% Inputs (workspace, optional): BIN, XMAX, OUT_DIR
% Output: fig4_snr_hist.png / .pdf, fig4_snr_hist.csv (per-site SNR)

if ~exist('BIN', 'var'),     BIN = 0.5; end
if ~exist('XMAX', 'var'),    XMAX = 20; end           % larger values pooled in the last bin
if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
DATA_ROOT = '\\vs03\vs03-vandc-2\Object_attention\Shapes\';
COL_ALL = [0.80 0.80 0.80];
COL_USED = [0.30 0.30 0.30];

% monkey, dataset file, panel label, channel range, arrays in the panel
S = {
 'N', 'Shapes_nat_9pos4',    'V1, 9 positions (a)',  1:512,    [1 2 3 4 5 8]
 'N', 'back_grid_half_NEW1', 'V1, grid (b)',         1:512,    4
 'N', 'Shapes_comp_back100', 'V1, complex images',   1:512,    []
 'N', 'Shapes_comp_back100', 'V4, complex images (c)', 513:768,  9:12
 'N', 'Shapes_comp_back100', 'IT, complex images (d)', 769:1024, 13:16
 'F', 'nat_9pos4',           'V1, 9 positions (a)',  1:512,    [2 5 7]
 'F', 'back_grid_half_NEW1', 'V1, grid (b)',         1:512,    3
 'F', 'comp_back100',        'V1, complex images',   1:512,    []
 'F', 'comp_back100',        'V4, complex images (c)', 833:1024, 14:16
 'F', 'comp_back100',        'IT, complex images (d)', 513:832,  9:13
};

snrCache = containers.Map;
edges = 0:BIN:XMAX + BIN;
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 2 30 11], ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', 7, ...
    'DefaultTextFontSize', 7, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
tl = tiledlayout(fig, 2, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
rows = {};
fprintf('\n%-3s %-24s %6s %5s | %6s %6s %6s | %8s %8s\n', 'M', 'panel', 'chans', 'days', 'median', '>=2', '>=5', 'used>=2', 'used>=5');
for k = 1:size(S, 1)
    [M, task, lab, chans, used] = S{k, :};
    key = [M task];
    if ~isKey(snrCache, key)
        m = matfile([DATA_ROOT 'monkey' M '\ObjAtt_' task '_normMUA.mat']);
        snrCache(key) = m.SNR;
    end
    SNR = snrCache(key);
    nDays = size(SNR, 2);
    snr = min(SNR(chans, :), [], 2);
    arr = ceil(chans(:) / 64);
    isUsed = ismember(arr, used);
    if isempty(used), isUsed = false(size(arr)); end

    x = min(max(snr, 0), XMAX + BIN / 2);          % pool tails into the end bins
    ax = nexttile(tl);
    hold(ax, 'on');
    histogram(ax, x, edges, 'FaceColor', COL_ALL, 'EdgeColor', 'w', 'LineWidth', 0.3, 'FaceAlpha', 1);
    if any(isUsed)
        histogram(ax, x(isUsed), edges, 'FaceColor', COL_USED, 'EdgeColor', 'w', 'LineWidth', 0.3, 'FaceAlpha', 1);
    end
    yl = ylim(ax);
    plot(ax, [2 2], yl, '--', 'Color', [0.85 0.45 0.1], 'LineWidth', 0.8);
    plot(ax, [5 5], yl, ':', 'Color', [0.85 0.45 0.1], 'LineWidth', 0.8);
    set(ax, 'XLim', [0 XMAX + BIN], 'XTick', 0:5:XMAX, 'YLim', yl);
    ax.XTickLabel{end} = sprintf('\\geq%g', XMAX);
    if any(isUsed)
        sub = {sprintf('%d chans, panel arrays %s', numel(snr), strtrim(num2str(used))), ...
            sprintf('in panel: %d \\geq 2, %d \\geq 5', sum(snr(isUsed) >= 2), sum(snr(isUsed) >= 5))};
    else
        sub = {sprintf('%d chans (not in Fig. 4)', numel(snr)), ...
            sprintf('%d \\geq 2, %d \\geq 5', sum(snr >= 2), sum(snr >= 5))};
    end
    title(ax, [{sprintf('Monkey %s, %s', M, lab)}, sub], 'FontWeight', 'normal', 'FontSize', 7);
    if mod(k, 5) == 1, ylabel(ax, 'Sites'); end
    if k > 5, xlabel(ax, 'SNR (min over days)'); end

    fprintf('%-3s %-24s %6d %5d | %6.2f %6d %6d | %8d %8d   (<0: %d, >%g: %d)\n', M, lab, numel(snr), nDays, ...
        median(snr), sum(snr >= 2), sum(snr >= 5), sum(snr(isUsed) >= 2), sum(snr(isUsed) >= 5), ...
        sum(snr < 0), XMAX, sum(snr > XMAX));
    rows = [rows; [repmat({M}, numel(snr), 1), repmat({lab}, numel(snr), 1), num2cell(chans(:)), ...
        num2cell(arr), num2cell(isUsed), num2cell(snr)]]; %#ok<AGROW>
end
lg = legend(nexttile(tl, 1), {'All channels of the area', 'Arrays in the panel', 'SNR 2', 'SNR 5'}, ...
    'Location', 'northeast', 'Box', 'off', 'FontSize', 6);
lg.ItemTokenSize = [10 8];

exportgraphics(fig, fullfile(OUT_DIR, 'fig4_snr_hist.png'), 'Resolution', 300);
exportgraphics(fig, fullfile(OUT_DIR, 'fig4_snr_hist.pdf'), 'ContentType', 'vector');
writetable(cell2table(rows, 'VariableNames', {'monkey', 'panel', 'channel', 'array', 'in_panel', 'snr_min_day'}), ...
    fullfile(OUT_DIR, 'fig4_snr_hist.csv'));
fprintf('saved %s\n', fullfile(OUT_DIR, 'fig4_snr_hist.{png,pdf,csv}'));
