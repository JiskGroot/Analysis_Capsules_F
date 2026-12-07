%% fig4a_baseline_fig.m
% Is the pre-stimulus attended - distractor difference 0 at every RF
% position? (9-position V1 data, nat_9pos4.) Loads the fig4a_final.m output
% of fig4a_snr_lines.m (TAG, default '_snrLinesNorm': lines SNR, per-site
% normalisation, no baseline correction; the file holds both baseline
% choices).
%
% Per monkey (row):
%  a  att - dist over time per position (within-site model, 5-ms bins,
%     Gaussian s.d. 15 ms), the baseline window -200..0 ms marked
%  b  pre-stimulus att - dist per position: model estimate with hierarchical
%     bootstrap 95% CI (sites + trials), dots = single sites (mean over
%     configurations), joint Wald test that all 9 are 0
%  c  200-500 ms att - dist without (filled) and with (open) baseline
%     correction, 95% CI
% Output: results/fig4/fig4a_baseline<TAG>.png / .pdf

if ~exist('TAG', 'var'), TAG = '_snrLinesNorm'; end
OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4';
MK = 'NF'; nPos = 9; FS = 7;
COL_ATT = [46 184 84] / 255; COL_DIS = [140 71 184] / 255; GREY = [.5 .5 .5]; REF = [.78 .78 .78];
posCol = repmat(GREY, nPos, 1); posCol(2:4, :) = repmat(COL_ATT, 3, 1); posCol(6:8, :) = repmat(COL_DIS, 3, 1);
names = {'Bg', 'Border', 'Centre', 'Border', 'Gap', 'Border', 'Centre', 'Border', 'Bg'};
for m = 1:2, AA(m) = load(fullfile(OUT_DIR, sprintf('fig4a_final_%s%s.mat', MK(m), TAG))); end %#ok<SAGROW>
nm = ''; if isfield(AA(1), 'NORM'), nm = AA(1).NORM; end
if strcmp(nm, 'lines'), uLab = 'Att - dist (norm.)'; elseif strcmp(nm, 'peak'), uLab = 'Att - dist (peak = 1)'; else, uLab = 'Att - dist'; end

% diverging map purple - white - green
cmap = interp1([-1 0 1], [COL_DIS; 1 1 1; COL_ATT], linspace(-1, 1, 255));

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 24 18], ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', FS, ...
    'DefaultTextFontSize', FS, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off', ...
    'DefaultAxesTickLength', [0.015 0.015]);
for m = 1:2
    A = AA(m); y0 = 18.0 - 8.3 * m;
    tK = A.tbin >= -200 & A.tbin <= 500;

    % a: position x time map
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.6 y0 6.6 5.6]);
    cl = 0.02 * ceil(prctile(abs(A.aTs(:, tK)), 98, 'all') / 0.02);
    imagesc(ax, A.tbin(tK), 1:nPos, A.aTs(:, tK)); hold(ax, 'on');
    colormap(ax, cmap); clim(ax, [-cl cl]);
    xline(ax, 0, 'k-', 'LineWidth', 0.5);
    plot(ax, [-200 0], [nPos + 0.55 nPos + 0.55], 'k-', 'LineWidth', 2.5, 'Clipping', 'off');
    set(ax, 'YTick', 1:nPos, 'YTickLabel', compose('%d %s', (1:nPos)', string(names')), 'XTick', -200:100:500);
    xlabel(ax, 'Time (ms)');
    cb = colorbar(ax); cb.Label.String = uLab; cb.TickDirection = 'out';
    title(ax, sprintf('Monkey %s (n = %d sites)', MK(m), A.nSite), 'FontWeight', 'bold', 'HorizontalAlignment', 'left', ...
        'Units', 'normalized', 'Position', [-0.25 1.08]);
    text(ax, 0, 1.01, 'a  att - dist over time (bar: baseline window)', 'Units', 'normalized', 'VerticalAlignment', 'bottom');

    % b: baseline per position
    ax = axes(fig, 'Units', 'centimeters', 'Position', [10.3 y0 6 5.6]); hold(ax, 'on');
    sb = A.siteBase;
    yl = prctile(abs(sb(:)), 97);
    yl = max(yl, max(abs(A.ciBase(:))) * 1.3);
    rng(1);
    for p = 1:nPos
        v = sb(:, p); v = v(isfinite(v));
        scatter(ax, p + 0.28 * (rand(size(v)) - 0.5), v, 3, posCol(p, :), 'filled', 'MarkerFaceAlpha', 0.25, ...
            'MarkerEdgeColor', 'none');
    end
    yline(ax, 0, 'Color', [.3 .3 .3], 'LineWidth', 0.5);
    for p = 1:nPos
        plot(ax, [p p], A.ciBase(p, :), 'k-', 'LineWidth', 1.5);
        plot(ax, p, A.aBase(p), 'o', 'MarkerSize', 5, 'MarkerFaceColor', posCol(p, :), 'MarkerEdgeColor', 'k', ...
            'LineWidth', 0.5);
        if A.pBaseHolm(p) < 0.05
            text(ax, p, A.ciBase(p, 2), '*', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 9);
        end
    end
    set(ax, 'XLim', [0.4 nPos + 0.6], 'YLim', [-yl yl], 'XTick', 1:nPos);
    xlabel(ax, 'RF position'); ylabel(ax, sprintf('%s, -200..0 ms', uLab));
    text(ax, 0, 1.01, sprintf('b  baseline: estimate, 95%% CI, sites;  all 0: \\chi^2(9) = %.1f, P = %.2g', ...
        A.chiBase, A.pBaseAll), 'Units', 'normalized', 'VerticalAlignment', 'bottom');
    text(ax, 0.02, 0.02, sprintf('site s.d. %.3f (median over positions)', median(std(sb, 0, 1, 'omitnan'))), ...
        'Units', 'normalized', 'Color', [.4 .4 .4], 'VerticalAlignment', 'bottom', 'FontSize', FS - 1);

    % c: window estimate with and without baseline correction
    ax = axes(fig, 'Units', 'centimeters', 'Position', [17.9 y0 5.6 5.6]); hold(ax, 'on');
    if A.BASELINE
        aU = A.aAlt; ciU = A.ciAlt; pU = A.pAltHolm; aC = A.aW; ciC = A.ci; pC = A.pHolm;
    else
        aU = A.aW; ciU = A.ci; pU = A.pHolm; aC = A.aAlt; ciC = A.ciAlt; pC = A.pAltHolm;
    end
    yline(ax, 0, 'Color', REF);
    d = 0.17;
    plot(ax, (1:nPos) - d, aU, '-', 'Color', [.6 .6 .6], 'LineWidth', 0.5);
    plot(ax, (1:nPos) + d, aC, ':', 'Color', [.6 .6 .6], 'LineWidth', 0.5);
    for p = 1:nPos
        plot(ax, [p p] - d, ciU(p, :), '-', 'Color', posCol(p, :), 'LineWidth', 1.3);
        h1 = plot(ax, p - d, aU(p), 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', posCol(p, :), 'MarkerEdgeColor', 'w');
        plot(ax, [p p] + d, ciC(p, :), '-', 'Color', posCol(p, :), 'LineWidth', 1.3);
        h2 = plot(ax, p + d, aC(p), 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', posCol(p, :), ...
            'LineWidth', 1);
        if pU(p) < 0.05, text(ax, p - d, max(ciU(p, :)), '*', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom'); end
        if pC(p) < 0.05, text(ax, p + d, max(ciC(p, :)), '*', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                'Color', [.4 .4 .4]); end
    end
    set(ax, 'XLim', [0.4 nPos + 0.6], 'XTick', 1:nPos);
    xlabel(ax, 'RF position'); ylabel(ax, sprintf('%s, %d-%d ms', uLab, A.WIN));
    text(ax, 0, 1.01, 'c  effect without / with baseline correction', 'Units', 'normalized', 'VerticalAlignment', 'bottom');
    legend(ax, [h1 h2], {'no correction', 'baseline-corrected'}, 'Location', 'southwest', 'Box', 'off', 'FontSize', FS - 1);
end
annotation(fig, 'textbox', [0.01 0.0 0.98 0.04], 'EdgeColor', 'none', 'FontSize', FS - 1, 'Color', [.35 .35 .35], ...
    'String', sprintf(['Within site x configuration model; CIs from hierarchical bootstrap (sites + trials, %d draws); ' ...
    '* Holm P < 0.05 over 9 positions. Positions 2-4 attended object, 6-8 distractor object, 1/9 background, 5 gap.'], A.NBOOT));
exportgraphics(fig, fullfile(OUT_DIR, ['fig4a_baseline' TAG '.png']), 'Resolution', 300);
exportgraphics(fig, fullfile(OUT_DIR, ['fig4a_baseline' TAG '.pdf']), 'ContentType', 'vector');
