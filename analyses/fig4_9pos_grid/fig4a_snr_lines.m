%% fig4a_snr_lines.m
% Fig. 4a (V1, 9 RF positions, nat_9pos4) with the lines-dataset site
% thresholds: monkey N SNR > 0.7, monkey F SNR > 0.5 (SNR = normMUA SNR,
% defined as for the lines dataset: max over early/late x object on the RF,
% see SNR_AGG = 'lines' in fig4a_final.m). Sites with spontaneous trial s.d.
% > 5x the monkey median are dropped as artefact channels (NOISE_MAX). Same analysis as fig4a_final.m: within site x
% configuration model, no baseline subtraction, hierarchical bootstrap,
% F positions relabelled to the true RF frame (POS_FRAME = 'true').
%
% Runs fig4a_final.m for both monkeys (SAVE_TAG '_snrLines', so the Fig. 4
% files are not overwritten), then plots one row per monkey: 3D ribbons of
% modulation over time per position + 200-500 ms profile with 95% CI.
% Output: results/fig4/fig4a_snrLines.png / .pdf

OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4';
CODE_DIR = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\';
TH = struct('N', 0.7, 'F', 0.5);
if ~exist('NORM', 'var'), NORM = 'none'; end           % 'lines': per-site (x - spont) / response scale
if ~exist('BASELINE', 'var'), BASELINE = false; end    % subtract pre-stimulus att - dist per observation
TAG = '_snrLines';
if strcmp(NORM, 'lines'), TAG = [TAG 'Norm']; elseif strcmp(NORM, 'peak'), TAG = [TAG 'Peak']; end
if BASELINE, TAG = [TAG 'BC']; end
MK = 'NF';
if ~exist('RERUN', 'var'), RERUN = true; end

for m = 1:2
    f = fullfile(OUT_DIR, sprintf('fig4a_final_%s%s.mat', MK(m), TAG));
    if RERUN || ~isfile(f)
        runOne(MK(m), TH.(MK(m)), TAG, OUT_DIR, NORM, BASELINE);
    end
    AA(m) = load(f); %#ok<SAGROW>
end

%% figure
COL_ATT = [46 184 84] / 255; COL_DIS = [140 71 184] / 255; REF = [.78 .78 .78];
CLIM = max(0.12, 0.02 * ceil(0.6 * max(arrayfun(@(A) max(abs(A.aTs(:))), AA)) / 0.02)); nPos = 9;
if strcmp(NORM, 'lines'), uLab = 'Att - dist (norm.)'; elseif strcmp(NORM, 'peak'), uLab = 'Att - dist (peak = 1)'; else, uLab = 'Att - dist'; end
if BASELINE, bLab = 'baseline-corrected'; else, bLab = 'no baseline correction'; end
FS = 7;
cm = load([CODE_DIR 'cmap_3d.mat']);
names = {'Background', 'Border', 'Centre', 'Border', 'Gap', 'Border', 'Centre', 'Border', 'Background'};
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 1 20 16], ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', FS, ...
    'DefaultTextFontSize', FS, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
zl = [min(-0.25, 0.05 * floor(min(arrayfun(@(A) min(A.aTs(:)), AA)) / 0.05)), ...
      max(0.2, 0.05 * ceil(max(arrayfun(@(A) max(A.aTs(:)), AA)) / 0.05))];
xl = 0.05 * ceil(max(arrayfun(@(A) max(abs(A.ci(:))), AA)) / 0.05 + 0.4);
for m = 1:2
    A = AA(m); y0 = 16.2 - 7.5 * m;
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.3 y0 9.5 5.6]); hold(ax, 'on');
    tK = A.tbin >= -100 & A.tbin <= 500; tR = A.tbin(tK); HW = 0.36;
    for p = 1:nPos
        z = A.aTs(p, tK);
        surf(ax, tR, p + [-HW; HW], [z; z], [z; z], 'EdgeColor', 'none', 'FaceColor', 'interp');
        plot3(ax, tR, (p + HW) * ones(size(tR)), z, 'Color', [.1 .1 .1], 'LineWidth', 0.4);
    end
    colormap(ax, cm.cmap_3d); clim(ax, [-CLIM CLIM]);
    axis(ax, [-100 500 0.5 nPos + 0.5 zl]); view(ax, [-61 42]);
    set(ax, 'YDir', 'reverse', 'XTick', 0:200:400, 'YTick', 1:nPos, 'ZTick', [-0.2 0 0.2], 'Color', 'none');
    xlabel(ax, 'Time (ms)'); ylabel(ax, 'RF position'); zlabel(ax, uLab);
    title(ax, sprintf('Monkey %s, V1: SNR (lines def.) > %.1f, n = %d sites, %d arrays; norm. %s, %s', MK(m), A.SNR_TH, A.nSite, ...
        numel(unique(A.siteArr)), NORM, bLab), 'FontWeight', 'normal', 'HorizontalAlignment', 'left', 'Units', 'normalized', ...
        'Position', [0 1.02]);
    if m == 1, cb = colorbar(ax, 'Units', 'centimeters', 'Position', [10.9 y0 + 1 0.2 2.5]); cb.Label.String = uLab; end

    ax = axes(fig, 'Units', 'centimeters', 'Position', [13 y0 3.2 5.4]); hold(ax, 'on');
    patch(ax, [-xl xl xl -xl], [1.5 1.5 4.5 4.5], COL_ATT, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    patch(ax, [-xl xl xl -xl], [5.5 5.5 8.5 8.5], COL_DIS, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    xline(ax, 0, 'Color', REF);
    plot(ax, A.aAlt, 1:nPos, ':', 'Color', [.55 .55 .55]);               % the other baseline choice
    plot(ax, A.aW, 1:nPos, '-', 'Color', [.4 .4 .4]);
    for p = 1:nPos
        c = [.5 .5 .5];
        if p >= 2 && p <= 4, c = COL_ATT; elseif p >= 6 && p <= 8, c = COL_DIS; end
        plot(ax, A.ci(p, :), [p p], 'Color', c, 'LineWidth', 1.2);
        plot(ax, A.aW(p), p, 'o', 'MarkerSize', 4, 'MarkerFaceColor', c, 'MarkerEdgeColor', 'w');
        s = stars(A.pHolm(p));
        if ~isempty(s)
            if A.aW(p) > 0, ha = 'left'; xs = A.ci(p, 2) + 0.008; else, ha = 'right'; xs = A.ci(p, 1) - 0.008; end
            text(ax, xs, p + 0.15, s, 'HorizontalAlignment', ha);
        end
    end
    set(ax, 'YDir', 'reverse', 'YLim', [0.5 nPos + 0.5], 'XLim', [-xl xl], 'YTick', 1:nPos, ...
        'YTickLabel', compose('%d %s (%d)', (1:nPos)', string(names'), A.sitesPerPos(:)), 'YAxisLocation', 'right');
    xlabel(ax, sprintf('%s %d-%d ms (95%% CI)', uLab, A.WIN));
    if BASELINE, oth = 'without'; else, oth = 'with'; end
    text(ax, 0, -0.02, sprintf('dotted: %s baseline correction', oth), 'Units', 'normalized', ...
        'VerticalAlignment', 'bottom', 'FontSize', FS - 1, 'Color', [.4 .4 .4], 'Position', [0 1.01]);
end
exportgraphics(fig, fullfile(OUT_DIR, ['fig4a' TAG '.png']), 'Resolution', 300);
exportgraphics(fig, fullfile(OUT_DIR, ['fig4a' TAG '.pdf']), 'ContentType', 'vector');

function runOne(MONKEY, SNR_TH, SAVE_TAG, OUT_DIR, NORM, BASELINE) %#ok<INUSD>
POS_FRAME = 'true'; SNR_AGG = 'lines'; NOISE_MAX = 5; %#ok<NASGU>
run(fullfile(fileparts(mfilename('fullpath')), 'fig4a_final.m'));
end

function s = stars(p)
if p < 0.001, s = '***'; elseif p < 0.01, s = '**'; elseif p < 0.05, s = '*'; else, s = ''; end
end
