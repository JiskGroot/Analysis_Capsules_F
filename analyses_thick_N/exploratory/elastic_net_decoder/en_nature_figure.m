% en_nature_figure.m
% Nature-style figure (183 mm, double column) for the elastic-net attention
% onset analysis. Run en_nature_compute.m (and en_explore.m for panel e) first.
%
% One page per monkey and RF rule (main figure: MONKEY = 'N', RULE = 'margin';
% the other combinations are Extended Data), plus one Extended Data page with
% the elastic-net hyperparameter selection for both monkeys.
%   a  decoding accuracy (held-out trials, fixed 300-500 ms weights, 10-ms bins)
%   b  decoder output per object width, image mean +- s.e.m., shared-slope
%      logistic fits, onset markers, bars = output > 0 (P < 0.01, >= 30 ms)
%   c  elastic-net selection (Pieter's 10x2-fold CV, one-SE rule)
%   d  onset latency (fitted t0) per width, image-bootstrap 95% CI,
%      thin vs thick by image permutation
%   e  thin - thick onset difference across analysis choices
% Output: <resultsDir>/elastic_net_decoder/en_nature_<MONKEY>_<RULE>.pdf/.png,
%         en_nature_ED_selection.pdf/.png (in results_thick), en_nature_stats.txt

if ~exist('PAGES', 'var'), PAGES = {'N', 'margin'; 'N', 'strict'; 'F', 'margin'; 'F', 'strict'}; end

ST.colTier  = [184 184 184; 102 102 102; 13 13 13] / 255;
ST.edgeTier = [120 120 120; 60 60 60; 0 0 0] / 255;
ST.tierName = {'Thin', 'Medium', 'Thick'};
ST.fsTick = 6;  ST.fsLab = 7;  ST.fsAnn = 6;  ST.fsLet = 8;
ST.ref = [0.6 0.6 0.6];  ST.xlimT = [-100 500];
areas = {'V1', 'V4', 'IT'};
VAR = {'en_late', 'en_early', 'en_wide', 'win50', 'unit_match', 'snr_lo', 'snr_hi', 'template'};
VARN = {['Main (300' char(8211) '500 ms weights)'], ['Weights 150' char(8211) '300 ms'], ...
    ['Weights 100' char(8211) '500 ms'], 'Refit in 50-ms windows', 'Unit-count matched', ...
    ['SNR threshold ' char(215) '0.5'], ['SNR threshold ' char(215) '1.5'], ['No decoder (mean T' char(8211) 'D)']};

stats = {};
for pg = 1:size(PAGES, 1)
    MONKEY = PAGES{pg, 1};  RULE = PAGES{pg, 2};
    if MONKEY == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
    outDir = fullfile(cfg.resultsDir, 'elastic_net_decoder');
    NAT = load(fullfile(outDir, sprintf('en_nature_cache_%s.mat', MONKEY)));  NAT = NAT.NAT;
    exF = fullfile(outDir, sprintf('en_explore_%s.mat', MONKEY));
    if exist(exF, 'file'), EX = load(exF, 'T');  EX = EX.T; else, EX = []; end
    D = NAT.(RULE);
    tierLbl = arrayfun(@(t) sprintf('%s (%.1f%s%.1f%s)', ST.tierName{t}, NAT.tierWidthDeg(t, 1), ...
        char(8211), NAT.tierWidthDeg(t, 2), char(176)), 1:3, 'UniformOutput', false);

    W = 183;  H = 135;
    fig = new_fig(W, H);
    colX = [13 54 95];  colW = 33;

    % ---- a: accuracy -----------------------------------------------------------
    yA = 7;  hA = 25;
    for ai = 1:3
        A = D.(areas{ai});
        ax = mm_axes(fig, colX(ai), yA, colW, hA, H);
        title(ax, areas{ai}, 'FontSize', ST.fsLab, 'FontWeight', 'bold');
        if ~A.ok, axis(ax, 'off'); continue; end
        plot(ax, ST.xlimT, [0.5 0.5], '-', 'Color', ST.ref, 'LineWidth', 0.5);
        plot(ax, [0 0], [0.4 0.8], '-', 'Color', ST.ref, 'LineWidth', 0.5);
        h = gobjects(1, 3);
        for t = 1:3
            h(t) = plot(ax, NAT.tC, movmean(A.acc(:, t), 3), '-', 'Color', ST.colTier(t, :), 'LineWidth', 1);
        end
        xlim(ax, ST.xlimT);  ylim(ax, [0.4 0.8]);  ax.YTick = 0.4:0.1:0.8;  ax.XTickLabel = [];
        if ai == 1
            ylabel(ax, 'Decoding accuracy', 'FontSize', ST.fsLab);
            for t = 1:3
                text(ax, -90, 0.79 - 0.045 * (t - 1), tierLbl{t}, 'Color', ST.edgeTier(t, :), ...
                    'FontSize', 5, 'VerticalAlignment', 'top');
            end
        end
        text(ax, 495, 0.41, sprintf('%d units', A.nNonzero), 'FontSize', 5, 'Color', [0.4 0.4 0.4], ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
    end

    % ---- b: decoder output with logistic fits -------------------------------
    yB = 36;  hB = 30;
    yl = output_limits(D, areas);
    for ai = 1:3
        A = D.(areas{ai});
        ax = mm_axes(fig, colX(ai), yB, colW, hB, H);
        if ~A.ok, axis(ax, 'off'); continue; end
        plot(ax, ST.xlimT, [0 0], '-', 'Color', ST.ref, 'LineWidth', 0.5);
        plot(ax, [0 0], yl, '-', 'Color', ST.ref, 'LineWidth', 0.5);
        F = A.fit.shared;
        for t = 1:3
            m = A.curve(:, t);  s = A.sem(:, t);
            patch(ax, [NAT.tC; flipud(NAT.tC)], [m - s; flipud(m + s)], ST.colTier(t, :), ...
                'EdgeColor', 'none', 'FaceAlpha', 0.25);
        end
        for t = 1:3
            plot(ax, NAT.tC, A.curve(:, t), '-', 'Color', ST.colTier(t, :), 'LineWidth', 0.8);
            ok = isfinite(F.yFit(:, t));
            plot(ax, NAT.tC(ok), F.yFit(ok, t), '--', 'Color', ST.edgeTier(t, :), 'LineWidth', 0.6);
            t0 = shown_t0(A, F, t);
            if isfinite(t0)
                plot(ax, t0, yl(2) - 0.04 * diff(yl), 'v', 'MarkerSize', 3.2, 'MarkerFaceColor', ...
                    ST.colTier(t, :), 'MarkerEdgeColor', ST.edgeTier(t, :), 'LineWidth', 0.3);
            end
            draw_runs(ax, NAT.tC, A.sig(:, t), yl(1) + (0.03 + 0.045 * (t - 1)) * diff(yl), ST.colTier(t, :), 1.2);
        end
        xlim(ax, ST.xlimT);  ylim(ax, yl);
        xlabel(ax, 'Time from stimulus onset (ms)', 'FontSize', ST.fsLab);
        if ai == 1, ylabel(ax, {'Decoder output', '(s.d., attended > distractor)'}, 'FontSize', ST.fsLab); end
    end

    % ---- c: elastic-net selection (Pieter's CV) -------------------------------
    axc = mm_axes(fig, 145, yA, 33, 32, H);
    axk = mm_axes(fig, 145, yA + 46, 33, 14, H);
    plot_selection(axc, axk, D, areas, ST);

    % ---- d: onset latency per width -------------------------------------------
    yD = 82;  hD = 38;
    axd = mm_axes(fig, 13, yD, 44, hD, H);
    stats = [stats; plot_onsets(axd, D, areas, ST, NAT, MONKEY, RULE)]; %#ok<AGROW>

    % ---- e: robustness across analysis choices ---------------------------------
    FV = cell(1, 3);
    for ai = 1:3, FV{ai} = forest_values(D.(areas{ai}), EX, MONKEY, RULE, areas{ai}, VAR); end
    xlF = forest_limits(FV);
    for ai = 1:3
        ax = mm_axes(fig, 104 + (ai - 1) * 26.5, yD, 22, hD, H);
        plot_forest(ax, FV{ai}, areas{ai}, VARN, ST, ai == 1, xlF);
    end
    axk = mm_axes(fig, 104, yD + hD + 8, 75, 4, H);  axis(axk, 'off');
    xlim(axk, [0 75]);  ylim(axk, [0 1]);
    plot(axk, [1 4], [0.5 0.5], 'k-', 'LineWidth', 0.8);
    plot(axk, 2.5, 0.5, 'o', 'MarkerSize', 3.6, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
    text(axk, 5.5, 0.5, 'main, 95% CI', 'FontSize', 5);
    plot(axk, 25, 0.5, 'o', 'MarkerSize', 3, 'MarkerFaceColor', [0.3 0.3 0.3], 'MarkerEdgeColor', [0.3 0.3 0.3]);
    text(axk, 27, 0.5, 'P < 0.05', 'FontSize', 5);
    plot(axk, 40, 0.5, 'o', 'MarkerSize', 3, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.3 0.3 0.3]);
    text(axk, 42, 0.5, 'n.s. (image permutation)', 'FontSize', 5);

    % ---- panel letters -----------------------------------------------------------
    letter(fig, 'a', 2, 4, H, ST);  letter(fig, 'b', 2, yB - 2, H, ST);
    letter(fig, 'c', 131, 4, H, ST);  letter(fig, 'd', 2, yD - 3, H, ST);
    letter(fig, 'e', 62, yD - 3, H, ST);
    export_exact(fig, fullfile(outDir, sprintf('en_nature_%s_%s', MONKEY, RULE)), W, H);
    close(fig);
end

%% ---- Extended Data: elastic-net selection, both monkeys, both rules ----------
cfgN = config_thick();
fig = new_fig(183, 92);  H = 92;
mon = {'N', 'F'};  rul = {'margin', 'strict'};
for mi = 1:2
    if mon{mi} == 'F', cfg = config_thick_F(); else, cfg = cfgN; end
    NAT = load(fullfile(cfg.resultsDir, 'elastic_net_decoder', sprintf('en_nature_cache_%s.mat', mon{mi})));
    NAT = NAT.NAT;
    for ri = 1:2
        for ai = 1:3
            A = NAT.(rul{ri}).(areas{ai});
            x = 12 + ((ri - 1) * 3 + ai - 1) * 28.5;  y = 8 + (mi - 1) * 44;
            ax = mm_axes(fig, x, y, 23, 30, H);
            if ~A.ok, axis(ax, 'off'); continue; end
            plot_alpha_paths(ax, A, ST, mi == 1 && ri == 1 && ai == 1);
            title(ax, sprintf('%s %s, %s', mon{mi}, areas{ai}, rul{ri}), 'FontSize', ST.fsAnn, 'FontWeight', 'normal');
            if ai == 1 && ri == 1, ylabel(ax, 'CV accuracy (300-500 ms)', 'FontSize', ST.fsLab); end
            if mi == 2, xlabel(ax, 'Units with weight', 'FontSize', ST.fsLab); end
        end
    end
end
export_exact(fig, fullfile(cfgN.resultsDir, 'elastic_net_decoder', 'en_nature_ED_selection'), 183, H);
close(fig);

fid = fopen(fullfile(cfgN.resultsDir, 'elastic_net_decoder', 'en_nature_stats.txt'), 'w');
fprintf(fid, '%s\n', stats{:});
fclose(fid);
fprintf('%s\n', stats{:});

%% =============================================================================
function fig = new_fig(W, H)
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 W/10 H/10], ...
    'Renderer', 'painters', 'InvertHardcopy', 'off', 'Visible', 'off');
set(fig, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', ...
    'DefaultAxesFontSize', 6, 'DefaultTextFontSize', 6);
end

function ax = mm_axes(fig, x, yTop, w, h, H)
ax = axes(fig, 'Units', 'centimeters', 'Position', [x, H - yTop - h, w, h] / 10);
hold(ax, 'on');
set(ax, 'FontName', 'Arial', 'FontSize', 6, 'TickDir', 'out', 'TickLength', [0.025 0.025], ...
    'LineWidth', 0.5, 'Box', 'off', 'XColor', [0.15 0.15 0.15], 'YColor', [0.15 0.15 0.15], ...
    'Layer', 'top', 'Color', 'none');
end

function letter(fig, s, x, yTop, H, ST)
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [x, H - yTop - 4, 4, 4] / 10, ...
    'String', s, 'FontName', 'Arial', 'FontSize', ST.fsLet, 'FontWeight', 'bold', ...
    'EdgeColor', 'none', 'Margin', 0, 'VerticalAlignment', 'top');
end

function t0 = shown_t0(A, F, t)
% fitted onset, only for widths with decodable attention (en_decode gate)
t0 = F.t0(t);
if ~A.decodable(t), t0 = NaN; end
end

function yl = output_limits(D, areas)
v = [];
for ai = 1:3
    A = D.(areas{ai});
    if A.ok, v = [v; A.curve(:) + A.sem(:); A.curve(:) - A.sem(:)]; end %#ok<AGROW>
end
yl = [min(-0.3, floor(min(v) * 10) / 10), ceil(max(v) * 1.15 * 10) / 10];
end

function draw_runs(ax, tt, mask, y, col, lw)
mask = mask(:)';  d = diff([0 mask 0]);
on = find(d == 1);  off = find(d == -1) - 1;  dt = median(diff(tt)) / 2;
for k = 1:numel(on)
    plot(ax, [tt(on(k)) - dt, tt(off(k)) + dt], [y y], '-', 'Color', col, 'LineWidth', lw);
end
end

function plot_selection(ax, axk, D, areas, ST)
% Selected-alpha accuracy paths of the three areas, one-SE pick marked; key
% (line style, selected alpha, units in the final model) in axk.
ls = {'-', '--', ':'};
axis(axk, 'off');  xlim(axk, [0 33]);  ylim(axk, [-0.5 4]);
for ai = 1:3
    A = D.(areas{ai});
    if ~A.ok, continue; end
    a = find(A.alphaGrid == A.alpha, 1);
    plot(ax, A.cvNonzero(a, :), A.cvAcc(a, :), ls{ai}, 'Color', [0.2 0.2 0.2], 'LineWidth', 0.8);
    plot(ax, A.selNonzero, A.selAcc, 'p', 'MarkerSize', 5, 'MarkerFaceColor', [0.2 0.2 0.2], ...
        'MarkerEdgeColor', 'none');
    y = 3.4 - (ai - 1) * 1.1;
    plot(axk, [0 5], [y y], ls{ai}, 'Color', [0.2 0.2 0.2], 'LineWidth', 0.8);
    text(axk, 6.5, y, sprintf('%s: \\alpha = %.2g, %d units', areas{ai}, A.alpha, A.nNonzero), 'FontSize', 5);
end
plot(axk, 2.5, 0.1, 'p', 'MarkerSize', 5, 'MarkerFaceColor', [0.2 0.2 0.2], 'MarkerEdgeColor', 'none');
text(axk, 6.5, 0.1, 'one-s.e. choice', 'FontSize', 5);
xlabel(ax, 'Units with nonzero weight', 'FontSize', ST.fsLab);
ylabel(ax, {'Cross-validated accuracy', ['(300' char(8211) '500 ms)']}, 'FontSize', ST.fsLab);
title(ax, 'Elastic-net selection', 'FontSize', ST.fsLab, 'FontWeight', 'normal');
yv = ylim(ax);  ylim(ax, [0.5 max(0.9, yv(2))]);
end

function plot_alpha_paths(ax, A, ST, showLegend)
cols = repmat(linspace(0.8, 0.1, numel(A.alphaGrid))', 1, 3);
h = gobjects(1, numel(A.alphaGrid));
for a = 1:numel(A.alphaGrid)
    h(a) = plot(ax, A.cvNonzero(a, :), A.cvAcc(a, :), '-', 'Color', cols(a, :), 'LineWidth', 0.7);
end
plot(ax, xlim(ax), A.oneSE * [1 1], ':', 'Color', ST.ref, 'LineWidth', 0.5);
plot(ax, A.selNonzero, A.selAcc, 'p', 'MarkerSize', 5, 'MarkerFaceColor', [0.85 0.2 0.1], 'MarkerEdgeColor', 'none');
ylim(ax, [0.5 max(0.62, ceil(max(A.cvAcc(:)) * 20) / 20)]);
if showLegend
    legend(ax, h, arrayfun(@(a) sprintf('\\alpha = %.2g', a), A.alphaGrid, 'UniformOutput', false), ...
        'Box', 'off', 'Location', 'southeast', 'FontSize', 4.5);
end
end

function s = plot_onsets(ax, D, areas, ST, NAT, MONKEY, RULE)
off = [-0.22 0 0.22];  yAll = [];  s = {};
for ai = 1:3
    A = D.(areas{ai});
    if ~A.ok, continue; end
    F = A.fit.shared;
    t0 = arrayfun(@(t) shown_t0(A, F, t), 1:3);
    ci = F.ci;  ci(:, ~isfinite(t0)) = NaN;
    plot(ax, ai + off, t0, '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.5);
    for t = 1:3
        plot(ax, (ai + off(t)) * [1 1], ci(:, t), '-', 'Color', ST.colTier(t, :), 'LineWidth', 0.8);
        plot(ax, ai + off(t), t0(t), 'o', 'MarkerSize', 3.6, 'MarkerFaceColor', ST.colTier(t, :), ...
            'MarkerEdgeColor', ST.edgeTier(t, :), 'LineWidth', 0.3);
    end
    yAll = [yAll; ci(:)]; %#ok<AGROW>
    pairs = [1 3; 1 2; 2 3];
    nd = ~all(A.decodable(pairs), 2)';                   % comparisons with a non-decodable width
    F.diff(nd) = NaN;  F.pPerm(nd) = NaN;  F.diffCI(:, nd) = NaN;
    s{end + 1} = sprintf(['%s %s %s: t0 thin/medium/thick %s ms (95%% CI %s / %s / %s); thin-thick %+.0f ms ' ...
        '[%.0f, %.0f], P_perm = %.4f; thin-medium %+.0f P = %.4f; medium-thick %+.0f P = %.4f; ' ...
        'decodable %s; units %d (alpha %.2g); images %s; trials %s; free-slope t0 %s'], ...
        MONKEY, areas{ai}, RULE, mat2str(round(t0)), mat2str(round(ci(:, 1)')), mat2str(round(ci(:, 2)')), ...
        mat2str(round(ci(:, 3)')), F.diff(1), F.diffCI(1, 1), F.diffCI(2, 1), F.pPerm(1), F.diff(2), ...
        F.pPerm(2), F.diff(3), F.pPerm(3), mat2str(A.decodable), A.nNonzero, A.alpha, ...
        mat2str(A.nImages), mat2str(A.nTrials), mat2str(round(A.fit.free.t0))); %#ok<AGROW>
end
yAll = yAll(isfinite(yAll));
if isempty(yAll), yAll = [100; 300]; end
yLim = [floor(min(yAll) / 50) * 50, ceil(max(yAll) * 1.15 / 50) * 50];
for ai = 1:3
    A = D.(areas{ai});
    if ~A.ok, continue; end
    F = A.fit.shared;
    t0 = arrayfun(@(t) shown_t0(A, F, t), 1:3);
    for t = find(~isfinite(t0))
        text(ax, ai + off(t), yLim(1) + 0.06 * diff(yLim), 'n.d.', 'FontSize', 4.5, ...
            'HorizontalAlignment', 'center', 'Color', [0.5 0.5 0.5], 'Rotation', 90);
    end
    if ~isfinite(t0(1)) || ~isfinite(t0(3)), continue; end
    yB = max(F.ci(:, [1 3]), [], 'all') + 0.05 * diff(yLim);
    plot(ax, ai + [off(1) off(1) off(3) off(3)], yB + [-0.015 0 0 -0.015] * diff(yLim), '-', ...
        'Color', [0.2 0.2 0.2], 'LineWidth', 0.5);
    text(ax, ai, yB + 0.005 * diff(yLim), p_stars(F.pPerm(1), NAT.P.NPERM), 'FontSize', ST.fsAnn, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end
xlim(ax, [0.5 3.5]);  ylim(ax, yLim);
ax.XTick = 1:3;  ax.XTickLabel = areas;
ylabel(ax, 'Attention onset, t_0 (ms)', 'FontSize', ST.fsLab);
end

function V = forest_values(A, EX, MONKEY, RULE, area, VAR)
% Thin - thick differences for panel e. Row 1 = main analysis (with image-
% bootstrap CI); other rows from en_explore ('sigshared' metric). Nothing is
% shown when thin or thick is not decodable in the main analysis.
nV = numel(VAR);
V = struct('d', nan(nV, 1), 'p', nan(nV, 1), 'ci', nan(1, 2), 'note', '');
if ~A.ok, V.note = 'no units'; return; end
if ~all(A.decodable([1 3]))
    names = {'thin', 'medium', 'thick'};
    V.note = sprintf('%s n.d.', strjoin(names(~A.decodable & logical([1 0 1])), ', '));
    return;
end
F = A.fit.shared;
V.d(1) = F.diff(1);  V.p(1) = F.pPerm(1);  V.ci = F.diffCI(:, 1)';
for v = 2:nV
    if isempty(EX), break; end
    k = strcmp(EX.monkey, MONKEY) & strcmp(EX.rule, RULE) & strcmp(EX.area, area) & ...
        strcmp(EX.scores, VAR{v}) & strcmp(EX.metric, 'sigshared');
    if any(k), V.d(v) = EX.thin_minus_thick(k);  V.p(v) = EX.p_perm(k); end
end
end

function xl = forest_limits(FV)
xs = [];
for k = 1:numel(FV), xs = [xs; FV{k}.d; FV{k}.ci(:)]; end %#ok<AGROW>
xs = xs(isfinite(xs));
if isempty(xs), xs = [-50; 100]; end
step = 50;  if max(abs(xs)) <= 120, step = 25; end
xl = [min(-step, floor(min(xs) / step) * step), max(2 * step, ceil(max(xs) / step) * step)];
end

function plot_forest(ax, V, area, VARN, ST, showNames, xl)
nV = numel(VARN);
plot(ax, [0 0], [0.4 nV + 0.6], '-', 'Color', ST.ref, 'LineWidth', 0.5);
if isfinite(V.d(1))
    plot(ax, V.ci, [1 1], '-', 'Color', [0 0 0], 'LineWidth', 0.8);
    plot(ax, V.d(1), 1, 'o', 'MarkerSize', 3.6, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
end
for v = 2:nV
    if ~isfinite(V.d(v)), continue; end
    if V.p(v) < 0.05, fc = [0.3 0.3 0.3]; else, fc = 'w'; end
    plot(ax, V.d(v), v, 'o', 'MarkerSize', 3, 'MarkerFaceColor', fc, ...
        'MarkerEdgeColor', [0.3 0.3 0.3], 'LineWidth', 0.5);
end
if ~isempty(V.note)
    text(ax, mean(xl), (nV + 1) / 2, V.note, 'FontSize', 5, 'Color', [0.5 0.5 0.5], ...
        'HorizontalAlignment', 'center');
end
xlim(ax, xl);  ylim(ax, [0.4 nV + 0.6]);
tk = ax.XTick;  ax.XTick = tk(tk > xl(1));            % no label at the left edge (next to the neighbour)
set(ax, 'YDir', 'reverse', 'YTick', 1:nV);
if showNames, ax.YTickLabel = VARN; else, ax.YTickLabel = []; end
ax.YAxis.FontSize = 5;
xlabel(ax, ['t_0 thin ' char(8722) ' thick (ms)'], 'FontSize', ST.fsAnn);
title(ax, area, 'FontSize', ST.fsLab, 'FontWeight', 'bold');
end

function s = p_stars(p, nPerm)
if ~isfinite(p), s = 'n/a';
elseif p <= max(0.001, 1.1 / (nPerm + 1)), s = '***';
elseif p < 0.01, s = '**';
elseif p < 0.05, s = '*';
else, s = 'n.s.';
end
end

function export_exact(fig, base, W, H)
% Vector PDF at exactly W x H mm (no tight cropping), plus PNG preview.
fig.PaperUnits = 'centimeters';  fig.PaperSize = [W H] / 10;  fig.PaperPosition = [0 0 W H] / 10;
print(fig, [base '.pdf'], '-dpdf', '-vector');
print(fig, [base '.png'], '-dpng', '-r300');
fprintf('Saved %s.pdf/.png\n', base);
end
