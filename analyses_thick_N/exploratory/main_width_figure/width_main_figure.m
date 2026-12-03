% width_main_figure.m
% Main Nature figure (183 mm) for the object-width (thick2) dataset, monkeys N and F:
% attention reaches thin objects later.
%
%   a    task schematic, the three width groups drawn to scale (monkey N geometry)
%   b    monkey N, V1 attended vs distractor responses per width (attention-modulated sites,
%        width_resp_cache.m)
%   c    monkey N, V1 attended - distractor per width, overlaid
%   d    monkey N, single-trial decoding accuracy (in-sample % correct) per width, V1 / V4 / IT
%        (in-sample elastic net, en_insample.m: Pieter normalisation, alpha 0.5,
%        lambda with the highest in-sample accuracy, 300-500 ms weights applied per bin;
%        onsets and decodable bars from the decoder output; DEC_MODE = 'output' / 'norm' for variants)
%   e    monkey N, attention onset t0 per width (logistic, baseline and slope free per width (ONSET_FIT), on image-mean
%        decoder output), 95% image-bootstrap CI, thin vs thick width-label permutation
%   f-i  the same for monkey F
%
% Inputs (all computed before; nothing is refitted here):
%   results_thick[_F]/nature_fig_cache_rfov.mat   responses (build_nature_cache.m, '_rfov')
%   results_thick[_F]/elastic_net_decoder/en_insample_<M>_snr<thr>.mat   decoder (N 0.7, F 0.1)
% Output: results_thick/main_width_figure/Fig_width_main.pdf/.png, Fig_width_main_stats.txt
% The .ai file is made by width_main_to_ai.jsx (Illustrator, COM).

capsRoot = 'C:/Users/groot2/Documents/belangrijk/2026/Capsules';
outDir   = fullfile(capsRoot, 'results_thick', 'main_width_figure');
if ~exist(outDir, 'dir'), mkdir(outDir); end
areas = {'V1', 'V4', 'IT'};  mons = {'N', 'F'};
siteFile = {fullfile(capsRoot, 'results_thick', 'nature_fig_cache_rfov.mat'), ...
            fullfile(capsRoot, 'results_thick_F', 'nature_fig_cache_rfov.mat')};
% unified pipeline: no extra baseline correction, margin 0.5 deg, SNR N 0.7 / F 0.1
% (same SNR as the response panels)
decFile  = {fullfile(capsRoot, 'results_thick', 'elastic_net_decoder', 'en_insample_N_snr0.7.mat'), ...
            fullfile(capsRoot, 'results_thick_F', 'elastic_net_decoder', 'en_insample_F_snr0.1.mat')};

%% ---- Style ------------------------------------------------------------------
ST.colT     = [46 184 84] / 255;      % attended
ST.colD     = [140 71 184] / 255;     % distractor
ST.colTier  = [184 184 184; 102 102 102; 13 13 13] / 255;
ST.edgeTier = [120 120 120; 60 60 60; 0 0 0] / 255;
ST.tierName = {'Thin', 'Medium', 'Thick'};
ST.cue      = [255 205 0] / 255;
ST.ref      = [0.6 0.6 0.6];
ST.txt      = [0.15 0.15 0.15];
ST.note     = [0.42 0.42 0.42];
ST.fsTick = 6;  ST.fsLab = 7;  ST.fsAnn = 5.5;  ST.fsSmall = 5;
ST.xlimT  = [-100 500];

%% ---- Data ---------------------------------------------------------------------
SITE = cell(1, 2);  DEC = cell(1, 2);
for mi = 1:2
    s = load(siteFile{mi});  SITE{mi} = s.DATA;
    d = load(decFile{mi});   DEC{mi}  = d.OUT;
end
if ~exist('DEC_MODE', 'var'), DEC_MODE = 'acc'; end     % main figure: in-sample % correct (user's choice, 2026-10-23)
if ~exist('ONSET_FIT', 'var'), ONSET_FIT = 'free'; end   % onset model: 'free' (baseline and slope free per width; user's choice 2026-10-23) or 'shared' (one slope)
ST.onsetFit = ONSET_FIT;
CVA = cell(1, 2);
if strcmp(DEC_MODE, 'acc_cv')
    for mi = 1:2, CVA{mi} = load(fullfile(fileparts(decFile{mi}), sprintf('en_cv_acc_%s.mat', mons{mi}))).OUT; end   % en_cv_accuracy.m
end
% V1 responses with attention-modulated sites (width_resp_cache.m); falls back to the
% '_rfov' cache (all responsive sites) if the new cache is missing
RESP = [];
rc = fullfile(outDir, 'width_resp_cache.mat');
if exist(rc, 'file'), R = load(rc);  RESP = R.RESP; end

%% =============================================================================
%  Figure
%  =============================================================================
W = 183;  H = 242;
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 W / 10 H / 10], ...
    'Renderer', 'painters', 'InvertHardcopy', 'off', 'Visible', 'off');
set(fig, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', ...
    'DefaultAxesFontSize', ST.fsTick, 'DefaultTextFontSize', ST.fsTick);

% ---- a: schematic ------------------------------------------------------------------
GEO = SITE{1}.V1;                               % schematic geometry (monkey N)
if ~isempty(RESP) && isfield(RESP.N, 'armLenDeg')   % width_resp_cache has it at the current cfg.pixPerDeg
    for f = {'ppd', 'armLenDeg', 'armAngleDeg', 'tierWidthPxMid', 'tierWidthDeg'}, GEO.(f{1}) = RESP.N.(f{1}); end
end
draw_schematic(fig, 2, 3, 179, 51, H, GEO, ST);
letter(fig, 'a', 1.5, 2, H);

% ---- monkey blocks -------------------------------------------------------------------
decX = [17 53 89];  decW = 32;           % decoder row (+ onset panel at onX)
onX  = 142;  onW = 37;
blkTop = [66 157];  ltr = {'bcde', 'fghi'};     % top of the first axes row of each monkey block (mm)
hR = 27;  hD = 30;  rowGap = 12;  ltrUp = 4.8;  % row heights, gap between rows, letter offset above axes
for mi = 1:2
    D  = SITE{mi};  O = DEC{mi};  y0 = blkTop(mi);
    % block header
    axh = mm_axes(fig, 2, y0 - 10, 179, 4, H);  axis(axh, 'off');  xlim(axh, [0 179]);  ylim(axh, [0 1]);
    text(axh, 0, 0.5, sprintf('Monkey %s', mons{mi}), 'FontSize', ST.fsLab + 0.5, 'FontWeight', 'bold', 'Color', ST.txt);
    plot(axh, [19 179], [0.5 0.5], '-', 'Color', [0.82 0.82 0.82], 'LineWidth', 0.4);

    % row 1: V1 attended vs distractor per width
    V1 = D.V1;
    if ~isempty(RESP), V1 = RESP.(mons{mi}); end
    yMax = 0;
    for t = 1:3, yMax = max(yMax, max(movmean([V1.resp(t).muT; V1.resp(t).muD], 3))); end
    top = ceil(yMax * 1.15 * 5) / 5;  yLim = [-0.075 * top, top];
    for t = 1:3
        ax = mm_axes(fig, decX(t), y0, decW, hR, H);
        plot_response(ax, V1, t, ST, yLim, t == 1);
        title(ax, sprintf('%s (%.2f%s%.2f%s)', ST.tierName{t}, V1.tierWidthDeg(t, 1), char(8211), V1.tierWidthDeg(t, 2), char(176)), ...
            'FontSize', ST.fsLab, 'FontWeight', 'normal', 'Color', ST.txt);
        if t == 1, ylabel(ax, {'V1 response', unit_lbl(V1)}, 'FontSize', ST.fsLab); else, ax.YTickLabel = {}; end
    end
    letter(fig, ltr{mi}(1), 1.5, y0 - ltrUp, H);

    % attended - distractor per width, overlaid
    ax = mm_axes(fig, onX, y0, onW, hR, H);
    plot_td_overlay(ax, V1, ST);
    title(ax, ['V1 attended ' char(8722) ' distractor'], 'FontSize', ST.fsLab, 'FontWeight', 'normal', 'Color', ST.txt);
    letter(fig, ltr{mi}(2), onX - 14, y0 - ltrUp, H);

    % row 2: decoder per area, widths overlaid (one y range per monkey). DEC_MODE picks the
    % quantity: 'acc' (in-sample % correct; default), 'output' (decoder output, s.d.), 'acc_cv' (cross-validated percent
    % correct, en_cv_accuracy.m) or 'norm' (output scaled to each width's fitted plateau, 0-1)
    y1 = y0 + hR + rowGap;
    for ai = 1:3
        A = O.(areas{ai});  F = A.fit.(ST.onsetFit);
        switch DEC_MODE
            case 'acc_cv'
                Y = 100 * CVA{mi}.(areas{ai}).acc;  E = 100 * CVA{mi}.(areas{ai}).accSem;  yl = [40 80];  ref = 50;
                ylab = {'Decoding accuracy', '(% correct, cross-val.)'};
            case 'acc'
                Y = 100 * A.acc;  E = 100 * A.accSem;  yl = [40 80];  ref = 50;
                ylab = {'Decoding accuracy', '(% correct)'};
            case 'norm'
                Y = (A.curve - F.params(:, 1)') ./ F.params(:, 2)';  E = A.sem ./ F.params(:, 2)';  yl = [-0.45 1.3];  ref = 0;
                ylab = {'Decoder output', '(fraction of own plateau)'};
            otherwise
                Y = A.curve;  E = A.sem;  yl = decoder_ylim(O, areas);  ref = 0;
                ylab = {'Decoder output', '(s.d.)'};
        end
        ax = mm_axes(fig, decX(ai), y1, decW, hD, H);
        plot_decoder(ax, A, O.tC, ST, ai == 1, yl, Y, E, ref);
        if strcmp(DEC_MODE, 'norm')
            plot(ax, ST.xlimT, [1 1], ':', 'Color', ST.ref, 'LineWidth', 0.5);
            plot(ax, ST.xlimT, [0.5 0.5], '--', 'Color', ST.ref, 'LineWidth', 0.5);
            pl = 100 * F.params(:, 2)' / F.params(3, 2);
            text(ax, 495, yl(1) + 0.30 * diff(yl), sprintf('plateau %.0f / %.0f / 100%%', pl(1), pl(2)), ...
                'FontSize', ST.fsSmall, 'Color', ST.note, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
        end
        title(ax, areas{ai}, 'FontSize', ST.fsLab, 'FontWeight', 'bold', 'Color', ST.txt);
        if ai == 1, ylabel(ax, ylab, 'FontSize', ST.fsLab); else, ax.YTickLabel = {}; end
        if ai == 2, xlabel(ax, 'Time from stimulus onset (ms)', 'FontSize', ST.fsLab); end
    end
    letter(fig, ltr{mi}(3), 1.5, y1 - ltrUp, H);

    % onset per width
    ax = mm_axes(fig, onX, y1, onW, hD, H);
    plot_onsets(ax, O, areas, ST);
    title(ax, 'Attention onset', 'FontSize', ST.fsLab, 'FontWeight', 'normal', 'Color', ST.txt);
    letter(fig, ltr{mi}(4), onX - 14, y1 - ltrUp, H);
end

% key
axk = mm_axes(fig, decX(1), H - 5.5, 164, 3, H);  axis(axk, 'off');  xlim(axk, [0 164]);  ylim(axk, [0 1]);
plot(axk, 1, 0.5, 'v', 'MarkerSize', 3.2, 'MarkerFaceColor', [0.4 0.4 0.4], 'MarkerEdgeColor', 'k', 'LineWidth', 0.3);
text(axk, 2.8, 0.5, 'Onset t_0 (logistic fit)', 'FontSize', ST.fsSmall, 'Color', ST.txt);
plot(axk, [31 36], [0.5 0.5], '-', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2);
text(axk, 37.5, 0.5, ['Attention decodable (P < 0.01, ' char(8805) '30 ms; d, h)'], 'FontSize', ST.fsSmall, 'Color', ST.txt);
plot(axk, [88 93], [0.5 0.5], '-', 'Color', [0.2 0.2 0.2], 'LineWidth', 1.1);
text(axk, 94.5, 0.5, 'Attended > distractor (cluster test; b, c, f, g)', 'FontSize', ST.fsSmall, 'Color', ST.txt);

base = fullfile(outDir, 'Fig_width_main');
if ~strcmp(DEC_MODE, 'acc'), base = [base '_' DEC_MODE]; end
fig.PaperUnits = 'centimeters';  fig.PaperSize = [W H] / 10;  fig.PaperPosition = [0 0 W H] / 10;
print(fig, [base '.pdf'], '-dpdf', '-vector');
print(fig, [base '.png'], '-dpng', '-r400');
close(fig);
fprintf('Saved %s.pdf/.png\n', base);

if ~strcmp(DEC_MODE, 'acc'), return; end                     % variants: figure only
%% ---- Stats text -------------------------------------------------------------------
fid = fopen([base '_stats.txt'], 'w');
fprintf(fid, 'Fig_width_main - numbers (generated %s)\n\n', datestr(now, 'yyyy-mm-dd HH:MM'));
fprintf(fid, 'V1 RESPONSES (b, c, f, g): first bin of sustained attended > distractor (cluster test); late (300-500) and pre-stimulus (-100..0) A - D across sites\n');
for mi = 1:2
    V1 = SITE{mi}.V1;  if ~isempty(RESP), V1 = RESP.(mons{mi}); end
    if isfield(V1, 'P'), fprintf(fid, '  %s: SNR >= %.2g, RF margin %.2g deg, selection %s (P < %.2g), norm %s, stimulus baseline %d\n', mons{mi}, ...
            V1.P.SNR_THR, V1.P.RF_MARGIN_DEG, V1.P.RESP_SEL, V1.P.pThresh, getf(V1.P, 'NORM', 'peak'), getf(V1.P, 'STIM_BASE', 0)); end
    late = V1.tC >= 300 & V1.tC <= 500;  pre = V1.tC >= -100 & V1.tC <= 0;
    for t = 1:3
        r = V1.resp(t);  i = find(r.sigBin, 1);
        vL = mean(r.siteTD(:, late), 2);  vP = mean(r.siteTD(:, pre), 2);
        fprintf(fid, '  %s %s (%.2f-%.2f deg): n = %d sites, onset %s ms; late A-D %.3f (t %.1f); pre-stimulus %.3f (t %.1f) %s\n', ...
            mons{mi}, ST.tierName{t}, V1.tierWidthDeg(t, :), r.nSite, num_or(ifempty(V1.tC(i)), '%.0f'), ...
            mean(vL), mean(vL) / (std(vL) / sqrt(numel(vL))), mean(vP), mean(vP) / (std(vP) / sqrt(numel(vP))), unit_lbl(V1));
    end
end
fprintf(fid, ['\nDECODER (d, e, h, i; in-sample elastic net; logistic t0 (' ONSET_FIT ' fit: free = baseline and slope per width); image bootstrap CI;\n' ...
    'width-label permutation P; accuracy = 300-500 ms window, in-sample)\n']);
for mi = 1:2
    for ai = 1:3
        X = DEC{mi}.(areas{ai});  F = X.fit.(ST.onsetFit);
        fprintf(fid, ['  %s %s: %d/%d sites nonzero; t0 thin/med/thick = %.0f / %.0f / %.0f ms ' ...
            '(CI %.0f-%.0f / %.0f-%.0f / %.0f-%.0f); thin-thick %+.0f [%.0f, %.0f], P = %.3f; ' ...
            'window acc %.2f / %.2f / %.2f; bootstrap fit failures %s\n'], ...
            mons{mi}, areas{ai}, X.nNonzero, X.nCand, F.t0, F.ci(:), F.diff(1), F.diffCI(1), F.diffCI(2), F.pPerm(1), X.windowAcc, mat2str(F.fitFail, 2));
    end
    fprintf(fid, '  %s images per width %s, trials per width %s\n', mons{mi}, mat2str(DEC{mi}.V1.nImages), mat2str(DEC{mi}.V1.nTrials));
end
fclose(fid);
fprintf('Saved %s_stats.txt\n', base);

%% =============================================================================
%  Local functions
%  =============================================================================
function ax = mm_axes(fig, x, yTop, w, h, H)
ax = axes(fig, 'Units', 'centimeters', 'Position', [x, H - yTop - h, w, h] / 10);  hold(ax, 'on');
set(ax, 'FontName', 'Arial', 'FontSize', 6, 'TickDir', 'out', 'TickLength', [0.022 0.022], 'LineWidth', 0.5, ...
    'Box', 'off', 'XColor', [0.15 0.15 0.15], 'YColor', [0.15 0.15 0.15], 'Layer', 'top', 'Color', 'none');
end

function letter(fig, s, x, yTop, H)
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [x, H - yTop - 4, 4, 4] / 10, 'String', s, ...
    'FontName', 'Arial', 'FontSize', 8, 'FontWeight', 'bold', 'EdgeColor', 'none', 'Margin', 0, 'VerticalAlignment', 'top');
end

function draw_schematic(fig, x, yTop, w, h, H, V1, ST)
% Panel a. 2 x 3 grid of stimulus displays (monkey N geometry, to scale), each on a
% grey 'screen' tile. Columns: thin / medium / thick (median width of each group). Rows: the
% same V1 RF (square, identical position in every tile) lies on the attended
% object (top) or on the distractor (bottom) -- same image, the other arm cued (attended arm
% on top at the junction).
ax = mm_axes(fig, x, yTop, w, h, H);  axis(ax, 'off');
xlim(ax, [0 w]);  ylim(ax, [0 h]);  ax.DataAspectRatio = [1 1 1];  ax.Clipping = 'off';
k    = 1.56;                                   % mm per degree (N at 25.86 px/deg; same drawing size as the old 2.7 mm per 44.82-px 'deg')
L    = V1.armLenDeg * k;  half = V1.armAngleDeg / 2;
wd   = V1.tierWidthPxMid(:)' / V1.ppd * k;     % arm widths (mm)
rfD  = 7.0 * k;  rfS = 2.0 * k;                % RF 7 deg from the junction on the lower arm, 2 deg square
SB   = 4;                                      % scale bar (deg)
uU   = [cosd(half), sind(half)];  uL = [cosd(half), -sind(half)];
tileW = 44;  tileH = 21.5;  tileX = [42 88.5 135];  tileY = [24.5 1.0];  xLab = 15;  scr = [0.925 0.925 0.925];   % grid spans the panels below (to 179 mm)
ink = ST.txt;
% ---- column headers: width swatch + name + range
for c = 1:3
    xs = tileX(c) + tileW / 2 - 15;  rr = wd(c) / 2;                               % swatch drawn at the arm width
    capsule(ax, [xs, h - 2.4], [xs + 4, h - 2.4], rr, ST.colTier(c, :));
    text(ax, xs + 4 + rr + 1.4, h - 2.4, sprintf('%s  {\\fontsize{%g}\\color[rgb]{%.2f %.2f %.2f}%.2f%s%.2f%s}', ST.tierName{c}, ...
        ST.fsSmall, ST.note, V1.tierWidthDeg(c, 1), char(8211), V1.tierWidthDeg(c, 2), char(176)), ...
        'FontSize', ST.fsLab, 'Color', ink, 'VerticalAlignment', 'middle', 'Interpreter', 'tex');
end
% ---- row labels with object swatch
rowTxt = {{'RF on', 'attended object'}, {'RF on', 'distractor'}};  rowCol = {ST.colT, ST.colD};
for r = 1:2
    yc = tileY(r) + tileH / 2;
    capsule(ax, [xLab + 0.9, yc], [xLab + 3.6, yc], 0.9, rowCol{r});
    text(ax, xLab + 5.4, yc, rowTxt{r}, 'FontSize', ST.fsAnn + 0.5, 'Color', ink, 'VerticalAlignment', 'middle');
end
% ---- stimulus tiles
for r = 1:2
    for c = 1:3
        x0 = tileX(c);  y0 = tileY(r);
        rectangle(ax, 'Position', [x0, y0, tileW, tileH], 'Curvature', [0.12 0.2], 'FaceColor', scr, 'EdgeColor', 'none');
        J  = [x0 + (tileW - L * cosd(half)) / 2, y0 + tileH / 2];      % stimulus centred in its tile
        c0 = J + rfD * uL;                                           % RF: same place in every tile
        if r == 1, armA = uL;  armD = uU; else, armA = uU;  armD = uL; end
        capsule(ax, J, J + L * armD, wd(c) / 2, ST.colD);            % distractor underneath
        capsule(ax, J, J + L * armA, wd(c) / 2, ST.colT);            % attended on top
        dot(ax, J, 0.5, ST.cue);                                     % cue
        dot(ax, J + L * armA, 0.5, ST.cue);                          % target end
        rectangle(ax, 'Position', [c0 - rfS / 2, rfS, rfS], 'EdgeColor', [0.05 0.05 0.05], 'LineWidth', 0.65);
        if r == 1 && c == 1
            text(ax, J(1) - 1.1, J(2), 'Cue', 'HorizontalAlignment', 'right', 'FontSize', ST.fsSmall, 'Color', ink);
            pT = J + L * armA;
            text(ax, pT(1) + 1.0, pT(2) + 0.2, 'Target', 'HorizontalAlignment', 'left', 'FontSize', ST.fsSmall, 'Color', ink);
            text(ax, c0(1) + rfS / 2 + 0.6, c0(2) + rfS / 2 + 0.9, 'V1 RF', 'FontSize', ST.fsSmall, 'Color', ink, 'VerticalAlignment', 'bottom');
        end
        if r == 2 && c == 3                                          % scale bar
            plot(ax, x0 + tileW - 2 - [SB * k, 0], (y0 + 1.6) * [1 1], '-', 'Color', [0.1 0.1 0.1], 'LineWidth', 0.8);
            text(ax, x0 + tileW - 2 - SB * k / 2, y0 + 2.1, [num2str(SB) char(176)], 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                'FontSize', ST.fsSmall - 0.5, 'Color', ink);
        end
    end
end
end

function dot(ax, P, r, col)
rectangle(ax, 'Position', [P - r, 2 * r, 2 * r], 'Curvature', [1 1], 'FaceColor', col, 'EdgeColor', [0.3 0.27 0.05] .* (col(1) > 0.5) + [0 0 0], 'LineWidth', 0.25);
end

function capsule(ax, p0, p1, r, col)
u = (p1 - p0) / norm(p1 - p0);  n = [-u(2), u(1)];  a0 = atan2(n(2), n(1));
th1 = linspace(a0, a0 - pi, 40);  th0 = linspace(a0 + pi, a0, 40);
P = [p1 + r * [cos(th1') sin(th1')]; p0 + r * [cos(th0') sin(th0')]];
patch(ax, P(:, 1), P(:, 2), col, 'EdgeColor', 'none');
end

function plot_response(ax, D, t, ST, yLim, labelTraces)
r = D.resp(t);  tt = D.tC;  mT = movmean(r.muT, 3);  mD = movmean(r.muD, 3);
plot(ax, [0 0], yLim, '--', 'Color', ST.ref, 'LineWidth', 0.5);
fill(ax, [tt; flipud(tt)], [mT; flipud(mD)], ST.colT, 'FaceAlpha', 0.22, 'EdgeColor', 'none');
plot(ax, tt, mD, '-', 'Color', ST.colD, 'LineWidth', 1.0);
plot(ax, tt, mT, '-', 'Color', ST.colT, 'LineWidth', 1.0);
ySig = yLim(2) - 0.04 * diff(yLim);
draw_runs(ax, tt, r.sigBin, ySig, [0.2 0.2 0.2], 1.1);
iOn = find(r.sigBin, 1);
if ~isempty(iOn)
    text(ax, tt(iOn), ySig - 0.06 * diff(yLim), sprintf('%.0f ms', tt(iOn)), 'FontSize', ST.fsSmall, ...
        'Color', [0.2 0.2 0.2], 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
end
xlim(ax, ST.xlimT);  ylim(ax, yLim);  ax.XTick = 0:100:500;  ax.XTickLabel = {'0', '', '200', '', '400', ''};
ax.YTick = 0:yStep(yLim):yLim(2);
text(ax, 0.98, 0.05, sprintf('n = %d sites', r.nSite), 'Units', 'normalized', 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', 'FontSize', ST.fsSmall, 'Color', ST.note);
if labelTraces
    text(ax, 0.36, 0.27, 'Attended', 'Units', 'normalized', 'Color', ST.colT * 0.85, 'FontSize', ST.fsAnn, 'HorizontalAlignment', 'left');
    text(ax, 0.36, 0.14, 'Distractor', 'Units', 'normalized', 'Color', ST.colD, 'FontSize', ST.fsAnn, 'HorizontalAlignment', 'left');
end
end

function plot_td_overlay(ax, D, ST)
% Site-averaged attended - distractor difference per width (mean +- s.e.m. across
% sites, 20-ms running mean = two 10-ms bins, drawn at the midpoint of the pair so the curve
% is not shifted), with the cluster-test bars per width (on the unsmoothed bins).
tt = D.tC;  M = zeros(numel(tt), 3);  S = M;
for t = 1:3
    d = D.resp(t).siteTD;  M(:, t) = movmean(mean(d, 1)', [1 0]);  S(:, t) = movmean(std(d, 0, 1)' / sqrt(size(d, 1)), [1 0]);
end
tt = tt - median(diff(tt)) / 2;  M(1, :) = NaN;  S(1, :) = NaN;     % first point has only one bin
fin = all(isfinite(M), 2);  tt = tt(fin);  M = M(fin, :);  S = S(fin, :);  ttBars = D.tC;
lo = min(M(tt > -100, :) - S(tt > -100, :), [], 'all');  hi = max(M(tt > 0, :) + S(tt > 0, :), [], 'all');
st = 10 ^ floor(log10(hi)) / 2;  yl = [min(-st, floor(lo / st) * st), ceil(hi * 1.35 / st) * st];
plot(ax, ST.xlimT, [0 0], '-', 'Color', ST.ref, 'LineWidth', 0.5);
plot(ax, [0 0], yl, '--', 'Color', ST.ref, 'LineWidth', 0.5);
for t = 1:3
    patch(ax, [tt; flipud(tt)], [M(:, t) - S(:, t); flipud(M(:, t) + S(:, t))], ST.colTier(t, :), 'EdgeColor', 'none', 'FaceAlpha', 0.22);
end
for t = 1:3
    plot(ax, tt, M(:, t), '-', 'Color', ST.colTier(t, :), 'LineWidth', 1.0);
end
for t = 1:3
    y = yl(2) - (0.05 + 0.055 * (3 - t)) * diff(yl);
    draw_runs(ax, ttBars, D.resp(t).sigBin, y, ST.colTier(t, :), 1.1);
end
xlim(ax, ST.xlimT);  ylim(ax, yl);  ax.XTick = 0:200:400;
ylabel(ax, ['A ' char(8722) ' D ' unit_lbl(D)], 'FontSize', ST.fsLab);
end

function yl = decoder_ylim(O, areas)
% One y range for the three decoder panels of a monkey: data range (30-ms running mean
% +- s.e.m.) plus room below for the decodable bars and above for the onset triangles.
lo = 0;  hi = 0;
for ai = 1:3
    A = O.(areas{ai});  if ~A.ok, continue; end
    m = movmean(A.curve, 3);  s = movmean(A.sem, 3);
    lo = min(lo, min(m - s, [], 'all'));  hi = max(hi, max(m + s, [], 'all'));
end
r = hi - lo;  yl = [floor((lo - 0.30 * r) * 10) / 10, ceil((hi + 0.12 * r) * 10) / 10];
end

function plot_decoder(ax, A, tC, ST, showKey, yl, Y, E, ref)
% Decoder curves per width (Y +- E across images, 30-ms running mean): by default the in-sample
% decoder output in units of the s.d. of single-trial scores at 300-500 ms (pooled over widths;
% en_insample.m), the quantity the onsets are fitted on. Onset t0 triangles (logistic,
% logistic on the decoder output), decodable bars (decoder output > 0 across images).
if nargin < 7, Y = A.curve;  E = A.sem;  ref = 0; end
dy = diff(yl);
plot(ax, ST.xlimT, [ref ref], '-', 'Color', ST.ref, 'LineWidth', 0.5);
plot(ax, [0 0], yl, '-', 'Color', ST.ref, 'LineWidth', 0.5);
for t = 1:3
    m = movmean(Y(:, t), 3);  s = movmean(E(:, t), 3);
    patch(ax, [tC; flipud(tC)], [m - s; flipud(m + s)], ST.colTier(t, :), 'EdgeColor', 'none', 'FaceAlpha', 0.22);
end
F = A.fit.(ST.onsetFit);
for t = 1:3
    plot(ax, tC, movmean(Y(:, t), 3), '-', 'Color', ST.colTier(t, :), 'LineWidth', 1);
end
for t = 1:3
    t0 = F.t0(t);  if ~A.decodable(t), t0 = NaN; end
    if isfinite(t0)
        plot(ax, t0, yl(2) - 0.0375 * dy, 'v', 'MarkerSize', 3.2, 'MarkerFaceColor', ST.colTier(t, :), ...
            'MarkerEdgeColor', ST.edgeTier(t, :), 'LineWidth', 0.3);
    end
    draw_runs(ax, tC, A.sig(:, t), yl(1) + (0.03 + 0.04 * (3 - t)) * dy, ST.colTier(t, :), 1.2);
end
if dy > 5, st = 10; elseif dy > 1.5, st = 0.5; else, st = 0.2; end
xlim(ax, ST.xlimT);  ylim(ax, yl);  ax.YTick = ceil(yl(1) / st) * st:st:yl(2);  ax.XTick = 0:200:400;
text(ax, 495, yl(1) + 0.155 * dy, sprintf('%d sites', A.nNonzero), 'FontSize', ST.fsSmall, 'Color', ST.note, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
if showKey
    for t = 1:3
        text(ax, -90, yl(2) - (0.0375 + 0.085 * (t - 1)) * dy, sprintf('%s', ST.tierName{t}), 'Color', ST.edgeTier(t, :), ...
            'FontSize', ST.fsSmall, 'VerticalAlignment', 'top');
    end
end
end

function plot_onsets(ax, O, areas, ST)
off = [-0.22 0 0.22];  yLim = [100 490];
for ai = 1:3
    A = O.(areas{ai});
    if ~A.ok, continue; end
    F = A.fit.(ST.onsetFit);
    t0 = F.t0;  t0(~A.decodable) = NaN;
    ci = F.ci;  ci(:, ~isfinite(t0)) = NaN;
    plot(ax, ai + off, t0, '-', 'Color', [0.78 0.78 0.78], 'LineWidth', 0.5);
    for t = 1:3
        plot(ax, (ai + off(t)) * [1 1], ci(:, t), '-', 'Color', ST.colTier(t, :), 'LineWidth', 0.8);
        plot(ax, ai + off(t), t0(t), 'o', 'MarkerSize', 3.4, 'MarkerFaceColor', ST.colTier(t, :), ...
            'MarkerEdgeColor', ST.edgeTier(t, :), 'LineWidth', 0.3);
    end
    if isfinite(t0(1)) && isfinite(t0(3))
        yB = min(max(ci(:, [1 3]), [], 'all') + 0.04 * diff(yLim), yLim(2) - 0.07 * diff(yLim));
        plot(ax, ai + [off(1) off(1) off(3) off(3)], yB + [-0.015 0 0 -0.015] * diff(yLim), '-', ...
            'Color', [0.2 0.2 0.2], 'LineWidth', 0.5);
        text(ax, ai, yB + 0.004 * diff(yLim), p_stars(F.pPerm(1)), 'FontSize', ST.fsAnn, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
end
xlim(ax, [0.5 3.5]);  ylim(ax, yLim);  ax.XTick = 1:3;  ax.XTickLabel = areas;  ax.YTick = 100:100:400;
ylabel(ax, 'Onset t_0 (ms)', 'FontSize', ST.fsLab);
end

function draw_runs(ax, tt, mask, y, col, lw)
mask = mask(:)';  d = diff([0 mask 0]);  on = find(d == 1);  offI = find(d == -1) - 1;  dt = median(diff(tt)) / 2;
for k = 1:numel(on), plot(ax, [tt(on(k)) - dt, tt(offI(k)) + dt], [y y], '-', 'Color', col, 'LineWidth', lw); end
end

function s = p_stars(p)
% P at the permutation floor (1/1000) counts as the top tier.
if ~isfinite(p), s = ''; elseif p <= 0.0011, s = '***'; elseif p < 0.01, s = '**'; elseif p < 0.05, s = '*'; else, s = 'n.s.'; end
end

function s = yStep(yl)
if yl(2) > 1.2, s = 0.5; elseif yl(2) > 0.6, s = 0.2; else, s = 0.1; end
end

function s = unit_lbl(D)
% y-axis unit of the response panels: normalized to peak, or z (trial-to-trial SD)
s = '(normalized)';
if isfield(D, 'P') && isfield(D.P, 'NORM') && strcmp(D.P.NORM, 'z'), s = '(z)'; end
end

function s = num_or(v, fmt)
if isfinite(v), s = sprintf(fmt, v); else, s = 'none'; end
end

function v = ifempty(x)
if isempty(x), v = NaN; else, v = x; end
end

function v = getf(S, f, d)
if isfield(S, f), v = S.(f); else, v = d; end
end
