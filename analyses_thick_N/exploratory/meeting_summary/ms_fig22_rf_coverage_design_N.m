%% ms_fig22_rf_coverage_design_N.m
% Design-level RF-coverage check behind the AFA, monkey N (IT, lines). No neural data in
% a-c: for a hypothetical unit preferring rightward (0 deg) and a fixed RF circle, which of
% the presented displays put the TARGET arm in the RF when the target faces the preferred
% direction vs when it faces away?
%   'faces pref.' = target midpoint lies within +/-30 deg of 0 deg from the distractor
%   midpoint (targetDirDeg of the AFA quartet table); 'faces away' = within +/-30 deg of
%   180 deg. Each qualifying quartet gives one display per condition, and the two are the
%   SAME image with target and distractor swapped (so the stimulus in the RF is identical;
%   the target of one condition is the distractor of the other).
%   a  three RF positions (RF_RAD radius): along the preferred direction (+4, 0), orthogonal
%      (0, +4), centre (0, 0). All displays of a condition overlaid; thick = target arm
%      inside the RF.
%   b  per position: displays with the target arm in the RF, and mean target length in RF
%   c  map for preferred = 0 deg: mean target length in RF (pref - away) for an RF at every
%      position
%   d  the same map averaged over the real units' preferred directions (each unit's map in
%      its own preferred frame), with each unit's RF centre rotated into that frame and
%      coloured by its own imbalance
% Stimulus coordinates as stored (deg from the screen centre).
S = ms_style();
if ~exist('RF_RAD', 'var'), RF_RAD = 3; end        % deg
x_deg = 30;  ppd = 44.82;
cfg = config();
BASE = load(fullfile(cfg.matDir, 'Attention_TargetSide_Tuning_IT_directiondelta_N.mat'), 'OUT').OUT;
QT = BASE.QuartetTable;  ref = double(QT.stimRef(:));  td = double(QT.targetDirDeg(:));
AC = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'), 'ALLCOORDS').ALLCOORDS;
sn = fieldnames(AC);  [~, o] = sort(cellfun(@(x) sscanf(x, 'stim_%d'), sn));  sn = sn(o);  nStim = numel(sn);
G = zeros(nStim, 6);
for k = 1:nStim, a = AC.(sn{k});  G(k, :) = double([a.s(:)' a.t_fig(:)' a.t_back(:)']) / ppd; end
J = G(:, 1:2);  TE = G(:, 3:4);  DE = G(:, 5:6);              % junction, target end, distractor end

%% ---- example: preferred = 0 deg --------------------------------------------------------
[kP, kA] = sel_quartets(ref, td, 0, x_deg);
nD = numel(kP);
pos = [4 0; 0 4; 0 0];  posName = {'Along preferred (+4, 0)', 'Orthogonal (0, +4)', 'Centre (0, 0)'};
[cnt, len, lenSem] = deal(nan(3, 2));
for p = 1:3
    LP = arrayfun(@(k) seg_in_circle(J(k, :), TE(k, :), pos(p, :), RF_RAD), kP);
    LA = arrayfun(@(k) seg_in_circle(J(k, :), TE(k, :), pos(p, :), RF_RAD), kA);
    cnt(p, :) = [nnz(LP > 0), nnz(LA > 0)];  len(p, :) = [mean(LP), mean(LA)];
    lenSem(p, :) = [std(LP), std(LA)] / sqrt(nD);
    fprintf('%-26s target in RF: pref %2d/%d (%.2f deg), away %2d/%d (%.2f deg)\n', posName{p}, cnt(p, 1), nD, len(p, 1), cnt(p, 2), nD, len(p, 2));
end

%% ---- maps -----------------------------------------------------------------------------
gx = -10:0.25:10;  [GX, GY] = meshgrid(gx, gx);  P = [GX(:) GY(:)];
M0 = imbalance_map(P, J, TE, kP, kA, RF_RAD);
% real units (direction-tuned, with a THINGS RF): preferred direction and RF centre
FitLate = BASE.FitLate;  RFrange = BASE.RFrange(:);
pv = [FitLate.pValueApprox].';  prefAll = mod([FitLate.prefDeg].', 360);
RF = load(fullfile(cfg.matDir, 'THINGS_RF1s_N.mat'), 'all_centrex', 'all_centrey', 'all_szx');
uSel = find(isfinite(pv) & pv < 0.05);
[uPref, uRF, uImb] = deal([]);
Msum = zeros(size(P, 1), 1);
for i = uSel'
    ch = RFrange(i);  rf = [RF.all_centrex(ch), RF.all_centrey(ch)] / ppd;
    if ~(all(isfinite(rf)) && isfinite(RF.all_szx(ch)) && RF.all_szx(ch) > 0), continue; end
    [qP, qA] = sel_quartets(ref, td, prefAll(i), x_deg);
    if numel(qP) < 4, continue; end
    R = [cosd(prefAll(i)) -sind(prefAll(i)); sind(prefAll(i)) cosd(prefAll(i))];   % pref frame -> screen
    Msum = Msum + imbalance_map(P * R', J, TE, qP, qA, RF_RAD);
    uPref(end + 1, 1) = prefAll(i); %#ok<SAGROW>
    uRF(end + 1, :) = rf * R; %#ok<SAGROW>                       % screen -> pref frame (row vector * R)
    uImb(end + 1, 1) = imbalance_map(rf, J, TE, qP, qA, RF_RAD); %#ok<SAGROW>
end
nU = numel(uPref);  Mu = Msum / nU;
fprintf('%d units; own-RF imbalance (deg of target arm, pref - away): mean %+.2f, median %+.2f, %d/%d > 0\n', ...
    nU, mean(uImb), median(uImb), nnz(uImb > 0), nU);
along = uRF(:, 1);  [rr, pr] = corr(along, uImb, 'Type', 'Spearman');
fprintf('imbalance vs RF position along preferred axis: rho %+.2f, P %.2g; RF along: median %+.1f deg\n', rr, pr, median(along));

%% ---- figure -----------------------------------------------------------------------------
cT = [46 184 84] / 255;  cD = [140 71 184] / 255;  cRF = S.rf;  cP = S.ink;  cA = [0.62 0.62 0.62];
f = figure('Units', 'centimeters', 'Position', [2 2 34 25], 'Color', 'w', 'Visible', 'off');
lim = [-10.5 10.5];
% a: overlays
for p = 1:3
    for c = 1:2
        ax = ms_axes(f, [0.035 + (p - 1) * 0.325 + (c - 1) * 0.15, 0.555, 0.14, 0.29], S);
        if c == 1, ks = kP; ttl = 'target faces pref.'; else, ks = kA; ttl = 'target faces away'; end
        draw_overlay(ax, J, TE, DE, ks, pos(p, :), RF_RAD, cT, cD, cRF);
        xlim(ax, lim);  ylim(ax, lim);  axis(ax, 'square');  set(ax, 'XTick', [], 'YTick', []);  ax.XColor = 'none';  ax.YColor = 'none';
        title(ax, {ttl, sprintf('%d / %d displays, %.1f%s', cnt(p, c), nD, len(p, c), char(176))}, 'FontSize', 8, 'FontWeight', 'normal', 'Color', S.ink);
    end
    annotation(f, 'textbox', [0.035 + (p - 1) * 0.325, 0.865, 0.29, 0.03], 'String', posName{p}, 'EdgeColor', 'none', ...
        'FontName', S.font, 'FontSize', 9.5, 'FontWeight', 'bold', 'Color', S.ink, 'HorizontalAlignment', 'center');
end
annotation(f, 'textbox', [0.02 0.86 0.02 0.04], 'String', 'a', 'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 13, 'FontWeight', 'bold');
axL = axes(f, 'Position', [0.12 0.50 0.76 0.03]);  axis(axL, 'off');  hold(axL, 'on');  xlim(axL, [0 100]);  ylim(axL, [0 1]);
plot(axL, [0 3], [0.5 0.5], '-', 'Color', cT, 'LineWidth', 1);  text(axL, 3.8, 0.5, 'target arm', 'FontSize', 8, 'FontName', S.font);
plot(axL, [15 18], [0.5 0.5], '-', 'Color', cT, 'LineWidth', 3.5);  text(axL, 18.8, 0.5, 'target arm inside RF', 'FontSize', 8, 'FontName', S.font);
plot(axL, [36 39], [0.5 0.5], '-', 'Color', [cD 0.35], 'LineWidth', 1);  text(axL, 39.8, 0.5, 'distractor arm', 'FontSize', 8, 'FontName', S.font);
plot(axL, 53, 0.5, 'o', 'MarkerSize', 9, 'Color', cRF, 'LineWidth', 1.2);  text(axL, 54.8, 0.5, sprintf('RF, radius %g%s', RF_RAD, char(176)), 'FontSize', 8, 'FontName', S.font);
plot(axL, 68, 0.5, '+', 'MarkerSize', 7, 'Color', 'k', 'LineWidth', 1);  text(axL, 69.5, 0.5, 'fixation', 'FontSize', 8, 'FontName', S.font);
plot(axL, [78 82], [0.5 0.5], '-', 'Color', 'k', 'LineWidth', 1.2);  plot(axL, 82, 0.5, '>', 'MarkerSize', 4, 'MarkerFaceColor', 'k', 'Color', 'k');
text(axL, 83.5, 0.5, 'preferred = 0°', 'FontSize', 8, 'FontName', S.font);

% b: bars per position
ax = ms_axes(f, [0.06 0.10 0.22 0.30], S);
bw = 0.34;
for p = 1:3
    for c = 1:2
        x = p + (c - 1.5) * bw;  col = cP;  if c == 2, col = cA; end
        bar(ax, x, len(p, c), bw * 0.9, 'FaceColor', col, 'EdgeColor', 'none');
        plot(ax, [x x], len(p, c) + [-1 1] * lenSem(p, c), '-', 'Color', S.ink, 'LineWidth', 0.8);
        text(ax, x, len(p, c) + lenSem(p, c) + 0.08, sprintf('%d', cnt(p, c)), 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', 'FontSize', 7.5, 'FontName', S.font, 'Color', col * 0.9);
    end
end
xlim(ax, [0.4 3.6]);  set(ax, 'XTick', 1:3, 'XTickLabel', {'along pref.', 'orthogonal', 'centre'});
ylabel(ax, ['Target arm inside RF (' char(176) ', mean)']);
yl = ylim(ax);  ylim(ax, [0 yl(2) * 1.25]);
title(ax, {sprintf('%d displays per condition', nD), 'numbers = displays with target in RF'}, 'FontSize', 8.5, 'FontWeight', 'normal');
text(ax, 0.03, 0.97, 'faces pref.', 'Units', 'normalized', 'Color', cP, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 8.5, 'FontWeight', 'bold');
text(ax, 0.03, 0.89, 'faces away', 'Units', 'normalized', 'Color', cA, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 8.5, 'FontWeight', 'bold');
ms_letter(f, ax, 'b', S, 0.05);

% c, d: maps
cm = divmap(256);  cl = max(abs([M0; Mu])) * [-1 1];  cl = ceil(cl * 2) / 2;
for m = 1:2
    ax = ms_axes(f, [0.36 + (m - 1) * 0.30, 0.10, 0.22, 0.30], S);
    if m == 1, Z = reshape(M0, size(GX)); else, Z = reshape(Mu, size(GX)); end
    imagesc(ax, gx, gx, Z);  set(ax, 'YDir', 'normal');  colormap(ax, cm);  caxis(ax, cl);
    plot(ax, [-10 10], [0 0], ':', 'Color', [0.4 0.4 0.4]);  plot(ax, [0 0], [-10 10], ':', 'Color', [0.4 0.4 0.4]);
    plot(ax, 0, 0, 'k+', 'MarkerSize', 7, 'LineWidth', 1);
    quiver(ax, -9, -9, 3, 0, 0, 'Color', 'k', 'LineWidth', 1.2, 'MaxHeadSize', 0.6);
    text(ax, -9, -8, 'preferred', 'FontSize', 7.5, 'FontName', S.font);
    axis(ax, 'square');  xlim(ax, [-10 10]);  ylim(ax, [-10 10]);
    xlabel(ax, ['Along preferred direction (' char(176) ')']);  ylabel(ax, ['Orthogonal (' char(176) ')']);
    if m == 1
        th = linspace(0, 2 * pi, 100);
        for p = 1:3, plot(ax, pos(p, 1) + RF_RAD * cos(th), pos(p, 2) + RF_RAD * sin(th), '-', 'Color', [0.1 0.1 0.1], 'LineWidth', 0.8); end
        title(ax, 'Preferred = 0°: every RF position', 'FontSize', 9, 'FontWeight', 'normal');
        ms_letter(f, ax, 'c', S, 0.05);
    else
        scatter(ax, uRF(:, 1), uRF(:, 2), 22, uImb, 'filled', 'MarkerEdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.4);
        title(ax, {sprintf('Averaged over the %d units'' preferred directions', nU), ...
            sprintf('dots: unit RFs (own imbalance), %d/%d > 0, \\rho with position %+.2f', nnz(uImb > 0), nU, rr)}, 'FontSize', 9, 'FontWeight', 'normal');
        ms_letter(f, ax, 'd', S, 0.05);
        cb = colorbar(ax, 'Position', [ax.Position(1) + ax.Position(3) + 0.012, ax.Position(2), 0.01, ax.Position(4)]);
        cb.Label.String = ['Target in RF, pref. ' char(8722) ' away (' char(176) ')'];  cb.FontSize = 8;
    end
end
ms_header(f, S, 'Which displays put the target in the RF? Monkey N, IT lines', ...
    sprintf(['An RF on the preferred side gets the target more often when it faces preferred (%d vs %d of %d displays); ' ...
    'orthogonal (%d vs %d) and central (%d vs %d) RFs are about balanced. Real RFs: mean imbalance %+.2f%s.'], ...
    cnt(1, 1), cnt(1, 2), nD, cnt(2, 1), cnt(2, 2), cnt(3, 1), cnt(3, 2), mean(uImb), char(176)));
annotation(f, 'textbox', [0.02 0.0 0.96 0.03], 'String', sprintf(['Monkey N, IT lines, AFA quartets: "faces pref." = target midpoint within %d%s of the preferred direction ' ...
    'from the distractor midpoint, "faces away" = within %d%s of the opposite. RF = circle of radius %g%s. Target in RF = length of the target arm inside the circle. ' ...
    'b: bars mean %s s.e.m. over displays. c, d: red = target more in the RF when it faces preferred, blue = when it faces away. d: %d direction-tuned units with a THINGS RF, rotated into their own preferred frame.'], x_deg, char(176), x_deg, char(176), RF_RAD, char(176), char(177), nU), ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
nm = sprintf('Fig22_RF_coverage_design_N_r%g', RF_RAD);
ms_save(f, S, nm);  close(f);
fprintf('saved %s\n', nm);

%% ---- local functions --------------------------------------------------------------------
function [kP, kA] = sel_quartets(ref, td, prefD, x_deg)
% displays (first stimulus of each pair) where the target faces the preferred direction /
% faces away; one display per qualifying quartet in each condition
ang = mod(td - prefD + 180, 360) - 180;
toP = abs(ang) <= x_deg;  toA = abs(ang) >= 180 - x_deg;
kP = [ref(toP); ref(toA) + 1];  kA = [ref(toP) + 1; ref(toA)];
end

function M = imbalance_map(P, J, TE, kP, kA, r)
% mean target length inside a circle (radius r) at every row of P: pref - away
M = zeros(size(P, 1), 1);
for k = kP', M = M + seg_in_circle_vec(J(k, :), TE(k, :), P, r) / numel(kP); end
for k = kA', M = M - seg_in_circle_vec(J(k, :), TE(k, :), P, r) / numel(kA); end
end

function L = seg_in_circle_vec(p0, p1, C, r)
% length of segment p0-p1 inside circles centred at the rows of C
d = p1 - p0;  a = d * d';  F0 = p0 - C;
b = 2 * F0 * d';  cc = sum(F0 .^ 2, 2) - r ^ 2;  disc = b .^ 2 - 4 * a * cc;
L = zeros(size(C, 1), 1);  ok = disc > 0 & a > 0;
sq = sqrt(disc(ok));
t1 = min(max((-b(ok) - sq) / (2 * a), 0), 1);  t2 = min(max((-b(ok) + sq) / (2 * a), 0), 1);
L(ok) = max(t2 - t1, 0) * sqrt(a);
end

function L = seg_in_circle(p0, p1, c, r)
L = seg_in_circle_vec(p0, p1, c, r);
end

function draw_overlay(ax, J, TE, DE, ks, c, r, cT, cD, cRF)
th = linspace(0, 2 * pi, 120);
fill(ax, c(1) + r * cos(th), c(2) + r * sin(th), cRF, 'FaceAlpha', 0.08, 'EdgeColor', 'none');
for k = ks', plot(ax, [J(k, 1) DE(k, 1)], [J(k, 2) DE(k, 2)], '-', 'Color', [cD 0.25], 'LineWidth', 0.5); end
for k = ks', plot(ax, [J(k, 1) TE(k, 1)], [J(k, 2) TE(k, 2)], '-', 'Color', [cT 0.55], 'LineWidth', 0.6); end
for k = ks'
    p0 = J(k, :);  d = TE(k, :) - p0;  a = d * d';  f0 = p0 - c;  b = 2 * f0 * d';  q = f0 * f0' - r ^ 2;  disc = b ^ 2 - 4 * a * q;
    if disc <= 0, continue; end
    t = min(max(sort([(-b - sqrt(disc)) (-b + sqrt(disc))] / (2 * a)), 0), 1);
    if t(2) > t(1), plot(ax, p0(1) + t * d(1), p0(2) + t * d(2), '-', 'Color', cT, 'LineWidth', 2.2); end
end
plot(ax, c(1) + r * cos(th), c(2) + r * sin(th), '-', 'Color', cRF, 'LineWidth', 1.1);
plot(ax, 0, 0, 'k+', 'MarkerSize', 6, 'LineWidth', 0.9);
quiver(ax, -9.5, -9.5, 3, 0, 0, 'Color', 'k', 'LineWidth', 1, 'MaxHeadSize', 0.6);
end

function cm = divmap(n)
% blue - white - red
h = n / 2;  t = linspace(0, 1, h)';
b = [0.13 0.40 0.70];  rd = [0.80 0.25 0.12];
cm = [b + t .* (1 - b); 1 - t .* (1 - rd)];
end
