%% ms_fig24_coverage_examples.m
% RF coverage by facing direction for two example IT units of monkey N (lines), one with an
% RF off-centre and one with an RF near fixation (same selection as ms_fig23).
%   left   all AFA images on the screen with the unit's RF. Every image is shown with either
%          arm as the target, so each arm belongs to one display: its part inside the RF is
%          drawn green; parts outside the RF grey.
%   right  polar plot: mean target-arm length inside the RF per facing direction (from the
%          distractor midpoint to the target midpoint; 30-deg bins), with the unit's
%          measured preferred direction (black) and the
%          coverage-weighted direction (dashed).
S = ms_style();
if ~exist('RF_R', 'var'), RF_R = 0.5; end
ppd = 44.82;  cfg = config();
BASE = load(fullfile(cfg.matDir, 'Attention_TargetSide_Tuning_IT_directiondelta_N.mat'), 'OUT').OUT;
FitLate = BASE.FitLate;  RFrange = BASE.RFrange(:);
pv = [FitLate.pValueApprox].';  prefAll = mod([FitLate.prefDeg].', 360);
AC = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'), 'ALLCOORDS').ALLCOORDS;
sn = fieldnames(AC);  [~, o] = sort(cellfun(@(x) sscanf(x, 'stim_%d'), sn));  sn = sn(o);  nStim = numel(sn);
G = zeros(nStim, 6);
for k = 1:nStim, a = AC.(sn{k});  G(k, :) = double([a.s(:)' a.t_fig(:)' a.t_back(:)']) / ppd; end
QT = BASE.QuartetTable;  ref = double(QT.stimRef(:));  td = mod(double(QT.targetDirDeg(:)), 360);
J = G(ref, 1:2);  A1 = G(ref, 3:4);  A2 = G(ref, 5:6);          % per image: junction, arm 1 (target in display 1), arm 2
dir1 = td;  dir2 = mod(td + 180, 360);                           % facing direction when arm 1 / arm 2 is the target
RF = load(fullfile(cfg.matDir, 'THINGS_RF1s_N.mat'), 'all_centrex', 'all_centrey', 'all_szx');
% units and coverage (as ms_fig23)
Uu = struct('chan', {}, 'rf', {}, 'r', {}, 'pref', {}, 'c1', {}, 'c2', {}, 'R', {}, 'covDir', {});
for i = find(isfinite(pv) & pv < 0.05)'
    ch = RFrange(i);  rf = [RF.all_centrex(ch), RF.all_centrey(ch)] / ppd;  r = RF_R * RF.all_szx(ch) / ppd;
    if ~(all(isfinite(rf)) && isfinite(r) && r > 0), continue; end
    c1 = arrayfun(@(q) seg_in_circle(J(q, :), A1(q, :), rf, r), (1:numel(ref))');
    c2 = arrayfun(@(q) seg_in_circle(J(q, :), A2(q, :), rf, r), (1:numel(ref))');
    if sum(c1 + c2) == 0, continue; end
    z = sum(c1 .* exp(1i * deg2rad(dir1))) + sum(c2 .* exp(1i * deg2rad(dir2)));
    Uu(end + 1) = struct('chan', ch, 'rf', rf, 'r', r, 'pref', prefAll(i), 'c1', c1, 'c2', c2, ...
        'R', abs(z) / sum(c1 + c2), 'covDir', mod(rad2deg(angle(z)), 360)); %#ok<SAGROW>
end
rfAll = reshape([Uu.rf], 2, [])';  ecc = vecnorm(rfAll, 2, 2);  Rc = [Uu.R]';
[~, ex1] = max(Rc .* (ecc > 2));  [~, ex2] = min(ecc);
exs = [ex1 ex2];
exT = {'RF off-centre', 'RF near fixation'};

%% ---- figure -------------------------------------------------------------------------------
cT = [46 184 84] / 255;  colOf = @(th) cT;
cRF = S.rf;  edges = -15:30:345;  ctr = 0:30:330;
f = figure('Units', 'centimeters', 'Position', [2 2 26 25], 'Color', 'w', 'Visible', 'off');
for e = 1:2
    u = Uu(exs(e));  y0 = 0.505 - (e - 1) * 0.425;
    % left: all images with the in-RF parts in green
    ax = ms_axes(f, [0.05, y0, 0.40, 0.33], S);
    th = linspace(0, 2 * pi, 150);
    fill(ax, u.rf(1) + u.r * cos(th), u.rf(2) + u.r * sin(th), cRF, 'FaceAlpha', 0.06, 'EdgeColor', 'none');
    for q = 1:numel(ref)
        plot(ax, [J(q, 1) A1(q, 1)], [J(q, 2) A1(q, 2)], '-', 'Color', [0.80 0.80 0.80], 'LineWidth', 0.5);
        plot(ax, [J(q, 1) A2(q, 1)], [J(q, 2) A2(q, 2)], '-', 'Color', [0.80 0.80 0.80], 'LineWidth', 0.5);
    end
    for q = 1:numel(ref)
        seg_draw(ax, J(q, :), A1(q, :), u.rf, u.r, colOf(dir1(q)));
        seg_draw(ax, J(q, :), A2(q, :), u.rf, u.r, colOf(dir2(q)));
    end
    plot(ax, u.rf(1) + u.r * cos(th), u.rf(2) + u.r * sin(th), '-', 'Color', cRF, 'LineWidth', 1.3);
    plot(ax, 0, 0, 'k+', 'MarkerSize', 8, 'LineWidth', 1.1);
    axis(ax, 'equal');  xlim(ax, [-11 11]);  ylim(ax, [-11 11]);
    set(ax, 'XTick', -10:5:10, 'YTick', -10:5:10);  xlabel(ax, ['x (' char(176) ')']);  ylabel(ax, ['y (' char(176) ')']);
    title(ax, sprintf('%s: all %d images, both target assignments', exT{e}, numel(ref)), 'FontSize', 9.5, 'FontWeight', 'normal');
    ms_letter(f, ax, char('a' + 2 * (e - 1)), S, 0.035);
    % right: mean target length in the RF per facing direction
    d = [dir1; dir2];  c = [u.c1; u.c2];  bi = discretize(mod(d + 15, 360) - 15, edges);
    mc = accumarray(bi, c, [numel(ctr) 1], @mean, NaN);  nb = accumarray(bi, 1, [numel(ctr) 1]);
    axp = polaraxes(f, 'Position', [0.56, y0 + 0.01, 0.36, 0.30]);  hold(axp, 'on');
    for b = 1:numel(ctr)
        if nb(b) == 0 || ~isfinite(mc(b)), continue; end
        polarhistogram(axp, 'BinEdges', deg2rad(edges(b:b + 1)), 'BinCounts', mc(b), 'FaceColor', colOf(ctr(b)), ...
            'EdgeColor', 'w', 'FaceAlpha', 0.85);
    end
    rl = max(mc) * 1.12;  axp.RLim = [0 rl];
    polarplot(axp, deg2rad(u.pref) * [1 1], [0 rl], '-', 'Color', [0.1 0.1 0.1], 'LineWidth', 2.4);
    polarplot(axp, deg2rad(u.covDir) * [1 1], [0 rl], '--', 'Color', [0.1 0.1 0.1], 'LineWidth', 1.4);
    axp.ThetaTick = 0:45:315;  axp.FontSize = 8;  axp.RTick = 1:floor(rl);  axp.RTickLabel = {};
    title(axp, {'Mean target length inside the RF, by facing direction (rings every 1°)', ...
        sprintf('measured preferred %.0f%s (solid), coverage-weighted %.0f%s (dashed)', u.pref, char(176), u.covDir, char(176))}, ...
        'FontSize', 9, 'FontWeight', 'normal');
    ms_letter(f, axp, char('b' + 2 * (e - 1)), S, 0.03);
end
ms_header(f, S, 'How much target lands in the RF, and which way it faces', ...
    'Off-centre RF (a, b): targets facing the RF side cover it most, and the unit prefers about that direction. RF at fixation (c, d): all directions cover it about equally.');
annotation(f, 'textbox', [0.02 0.0 0.96 0.04], 'String', sprintf(['Monkey N, IT lines; units %d and %d (THINGS RF; circle radius %g x THINGS size, %.1f%s and %.1f%s). ' ...
    'Each image appears twice in the task, once with each arm as the target; green = part of the arm inside the RF. Polar: mean target length inside the RF over displays per 30%s bin of facing direction ' ...
    '(distractor midpoint to target midpoint). Preferred direction = AFA fit on the responses.'], ...
    Uu(ex1).chan, Uu(ex2).chan, RF_R, Uu(ex1).r, char(176), Uu(ex2).r, char(176), char(176)), ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
nm = 'Fig24_coverage_examples';  if RF_R ~= 0.5, nm = sprintf('%s_r%g', nm, RF_R); end
ms_save(f, S, nm);  close(f);
fprintf('saved %s (units %d, %d; R %.2f / %.2f; ecc %.1f / %.1f)\n', nm, Uu(ex1).chan, Uu(ex2).chan, Rc(ex1), Rc(ex2), ecc(ex1), ecc(ex2));

function L = seg_in_circle(p0, p1, c, r)
d = p1 - p0;  f0 = p0 - c;  a = d * d';  b = 2 * f0 * d';  cc = f0 * f0' - r ^ 2;  disc = b ^ 2 - 4 * a * cc;
if a == 0 || disc <= 0, L = 0; return; end
t = min(max(sort([(-b - sqrt(disc)) (-b + sqrt(disc))] / (2 * a)), 0), 1);  L = max(t(2) - t(1), 0) * sqrt(a);
end

function seg_draw(ax, p0, p1, c, r, col)
d = p1 - p0;  f0 = p0 - c;  a = d * d';  b = 2 * f0 * d';  cc = f0 * f0' - r ^ 2;  disc = b ^ 2 - 4 * a * cc;
if a == 0 || disc <= 0, return; end
t = min(max(sort([(-b - sqrt(disc)) (-b + sqrt(disc))] / (2 * a)), 0), 1);
if t(2) <= t(1), return; end
plot(ax, p0(1) + t * d(1), p0(2) + t * d(2), '-', 'Color', [col 0.45], 'LineWidth', 1.3);
end
