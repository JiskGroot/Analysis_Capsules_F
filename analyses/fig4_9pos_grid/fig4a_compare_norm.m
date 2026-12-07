%% fig4a_compare_norm.m
% Side by side: 9-position V1 attention surface without extra normalisation
% (normMUA as is) and with every channel scaled to peak = 1 (NORM = 'peak').
% Same sites (lines-style SNR, N > 0.7, F > 0.5, noise outliers dropped),
% no baseline correction, F at true RF positions.
% Needs fig4a_final_<M>_snrLines.mat and fig4a_final_<M>_snrLinesPeak.mat
% (fig4a_snr_lines.m with NORM = 'none' and 'peak').
% Output: results/fig4/fig4a_compare_norm.png / .pdf

OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4';
CODE_DIR = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\';
MK = 'NF'; VER = {'_snrLines', '_snrLinesPeak'};
VLAB = {'normMUA (not rescaled)', 'each channel peak = 1'};
COL_ATT = [46 184 84] / 255; COL_DIS = [140 71 184] / 255; REF = [.78 .78 .78];
nPos = 9; FS = 7; HW = 0.36;
cm = load([CODE_DIR 'cmap_3d.mat']);
for m = 1:2
    for v = 1:2
        A(m, v) = load(fullfile(OUT_DIR, sprintf('fig4a_final_%s%s.mat', MK(m), VER{v}))); %#ok<SAGROW>
    end
end
zl = [min(-0.25, 0.05 * floor(min(arrayfun(@(a) min(a.aTs(:)), A(:))) / 0.05)), ...
      max(0.2, 0.05 * ceil(max(arrayfun(@(a) max(a.aTs(:)), A(:))) / 0.05))];
CLIM = 0.12;
xl = 0.05 * ceil(max(arrayfun(@(a) max(abs(a.ci(:))), A(:))) / 0.05 + 0.3);

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 30 19], ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', FS, ...
    'DefaultTextFontSize', FS, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
for m = 1:2
    y0 = 19.4 - 8.5 * m;
    for v = 1:2
        a = A(m, v);
        ax = axes(fig, 'Units', 'centimeters', 'Position', [1.8 + 9.2 * (v - 1), y0, 7.6, 5.4]); hold(ax, 'on');
        tK = a.tbin >= -100 & a.tbin <= 500; tR = a.tbin(tK);
        for p = 1:nPos
            z = a.aTs(p, tK);
            surf(ax, tR, p + [-HW; HW], [z; z], [z; z], 'EdgeColor', 'none', 'FaceColor', 'interp');
            plot3(ax, tR, (p + HW) * ones(size(tR)), z, 'Color', [.1 .1 .1], 'LineWidth', 0.4);
        end
        colormap(ax, cm.cmap_3d); clim(ax, [-CLIM CLIM]);
        axis(ax, [-100 500 0.5 nPos + 0.5 zl]); view(ax, [-61 42]);
        set(ax, 'YDir', 'reverse', 'XTick', 0:200:400, 'YTick', 1:nPos, 'ZTick', [-0.2 0 0.2], 'Color', 'none');
        xlabel(ax, 'Time (ms)'); ylabel(ax, 'RF position'); zlabel(ax, 'Att - dist');
        title(ax, sprintf('Monkey %s: %s', MK(m), VLAB{v}), 'FontWeight', 'bold', 'HorizontalAlignment', 'left', ...
            'Units', 'normalized', 'Position', [0 1.04]);
        if m == 1 && v == 2
            cb = colorbar(ax, 'Units', 'centimeters', 'Position', [19.6 y0 + 1.6 0.2 2.4]);
            cb.Label.String = 'Att - dist'; cb.TickDirection = 'out';
        end
    end

    % profile: both versions on one axis
    ax = axes(fig, 'Units', 'centimeters', 'Position', [22.6 y0 3.4 5.4]); hold(ax, 'on');
    patch(ax, [-xl xl xl -xl], [1.5 1.5 4.5 4.5], COL_ATT, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
    patch(ax, [-xl xl xl -xl], [5.5 5.5 8.5 8.5], COL_DIS, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
    xline(ax, 0, 'Color', REF);
    d = 0.16;
    h = gobjects(1, 2);
    for v = 1:2
        a = A(m, v); off = (v - 1.5) * 2 * d;
        plot(ax, a.aW, (1:nPos) + off, '-', 'Color', [.6 .6 .6], 'LineWidth', 0.5);
        for p = 1:nPos
            c = [.5 .5 .5];
            if p >= 2 && p <= 4, c = COL_ATT; elseif p >= 6 && p <= 8, c = COL_DIS; end
            plot(ax, a.ci(p, :), [p p] + off, 'Color', c, 'LineWidth', 1.1);
            if v == 1
                hh = plot(ax, a.aW(p), p + off, 'o', 'MarkerSize', 4, 'MarkerFaceColor', c, 'MarkerEdgeColor', 'w');
            else
                hh = plot(ax, a.aW(p), p + off, 'o', 'MarkerSize', 4, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', c, ...
                    'LineWidth', 1);
            end
            if a.pHolm(p) < 0.05
                text(ax, a.ci(p, 1 + (a.aW(p) > 0)) + sign(a.aW(p)) * 0.006, p + off, stars(a.pHolm(p)), ...
                    'HorizontalAlignment', ifelse(a.aW(p) > 0, 'left', 'right'), 'VerticalAlignment', 'middle', 'FontSize', FS - 1);
            end
        end
        h(v) = hh;
    end
    set(ax, 'YDir', 'reverse', 'YLim', [0.5 nPos + 0.5], 'XLim', [-xl xl], 'YTick', 1:nPos, 'YTickLabel', ...
        compose('%d %s', (1:nPos)', string({'Bg', 'Border', 'Centre', 'Border', 'Gap', 'Border', 'Centre', 'Border', 'Bg'}')), ...
        'YAxisLocation', 'right');
    xlabel(ax, sprintf('Att - dist %d-%d ms (95%% CI)', A(m, 1).WIN));
    title(ax, {sprintf('n = %d sites; att - dist object', A(m, 1).nSite), ...
        sprintf('normMUA %+.3f [%+.3f %+.3f]', A(m, 1).con(1), A(m, 1).conCI(1, :)), ...
        sprintf('peak = 1 %+.3f [%+.3f %+.3f]', A(m, 2).con(1), A(m, 2).conCI(1, :))}, 'FontWeight', 'normal', 'FontSize', FS - 1);
    if m == 1
        legend(ax, h, {'normMUA', 'peak = 1'}, 'Location', 'southoutside', 'Box', 'off', 'Orientation', 'horizontal', ...
            'FontSize', FS - 1);
    end
end
annotation(fig, 'textbox', [0.01 0.0 0.98 0.03], 'EdgeColor', 'none', 'FontSize', FS - 1, 'Color', [.35 .35 .35], ...
    'String', ['Same sites in both versions (lines-style SNR: N > 0.7, F > 0.5; artefact channels dropped). No baseline ' ...
    'correction. Within site x configuration model; CI hierarchical bootstrap (sites + trials); * Holm P < 0.05.']);
exportgraphics(fig, fullfile(OUT_DIR, 'fig4a_compare_norm.png'), 'Resolution', 300);
exportgraphics(fig, fullfile(OUT_DIR, 'fig4a_compare_norm.pdf'), 'ContentType', 'vector');

function s = stars(p)
if p < 0.001, s = '***'; elseif p < 0.01, s = '**'; elseif p < 0.05, s = '*'; else, s = ''; end
end

function o = ifelse(c, a, b)
if c, o = a; else, o = b; end
end
