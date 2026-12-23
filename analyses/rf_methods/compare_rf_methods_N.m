% COMPARE_RF_METHODS_N  Monkey N receptive fields from three mapping methods, per channel.
%
%   1. Bar sweep, 2024-02-27 (Paolo, BO_nat): white 0.33-deg bar, 10 deg long,
%      on grey, sweeping 10 deg/s for 1 s in 4 directions (0/90/180/270),
%      centred on (3,-3) deg. Per direction the MUA time course is fit with a
%      1-D Gaussian; onset/offset = mu -/+ 1.95 sigma, converted to position by
%      the bar speed. Opposite directions are averaged, which cancels the
%      response latency. RF = box (left/right/top/bottom); size = sqrt(w*h).
%      Channels 1-512 (V1 arrays 1-8). File: BO_nat_normMUA_barsweep.mat.
%   2. Sparse noise, 2024-02-27/29 (Paolo, BO_nat): 1x1 deg white squares on
%      black, 5 per frame, 200 ms on / 200 ms off, 4 frames per trial, 21x21
%      grid centred on (5.5,-5.5) deg. Mean MUA 0-250 ms per square, fit with
%      a 2-D oriented Gaussian (Gauss2D_RFfit4_MUA, fminsearch). Channels
%      513-768 (arrays 9-12, V4). File: BO_nat_RFs_Sparsenoise.mat
%      (params = [x y sx sy theta] in px, rs = fit r, final_chns = Paolo's pick).
%   3. THINGS fits and Maureen's 2025 sparse noise, both via load_rf_N.m.
%
%   Each method uses its own px/deg: bar sweep/SN 2024 22.85 (LOG.Par.PixPerDeg),
%   THINGS 28.9, Maureen 25.62. Gaussian sizes are FWHM (2.355 sigma); the bar
%   box spans 3.9 sigma, so FWHM-equivalent = box size * 2.355/3.9 (still
%   inflated by temporal smear of the response).

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
BONAT = '\\vs03\VS03-VandC-3\BO_nat\Passive_fixation\monkeyN\';
OUT = fullfile(ROOT, 'results', 'rf_methods'); if ~exist(OUT, 'dir'), mkdir(OUT); end
addpath(fullfile(ROOT, 'Analysis_Capsules-main', 'analyses', 'dataset_pooling'));

SNR_BAR = 2;      % Paolo's cutoff in ana_RF_barsweep_Paolo.m
RS_SN24 = 0.5;    % fit r for Paolo's 2024 sparse noise (his commented rule was 0.25)

%% Bar sweep 2024 (V1)
B = load(fullfile(BONAT, 'BO_nat_normMUA_barsweep.mat'));
ppdB = B.LOG.Par.PixPerDeg;
bar.c  = (B.RF.centrex(:) + 1i * B.RF.centrey(:)) / ppdB;
bar.sz = B.RF.szdeg(:) * 2.355 / 3.9;                       % FWHM-equivalent
bar.box = [min(B.RF.XVEC1, [], 2) max(B.RF.XVEC1, [], 2) min(B.RF.YVEC1, [], 2) max(B.RF.YVEC1, [], 2)] / ppdB;
win = [B.LOG.RFx - B.LOG.BarDist/2, B.LOG.RFx + B.LOG.BarDist/2, B.LOG.RFy - B.LOG.BarDist/2, B.LOG.RFy + B.LOG.BarDist/2] / ppdB;
% temporal-Gaussian sigma was grid-searched over 0.01..0.2 s: a fit at the floor
% (Offs-Ons = 3.9*0.01 s) in any direction is a failed fit (tiny boxes at sweep edges)
sigB = (B.Offs - B.Ons) / 3.9;
bar.floor = any(sigB <= 0.0105, 2);
bar.keep = B.SNR(:) > SNR_BAR & all(B.SigDif, 2) & isfinite(bar.c) & B.RF.szdeg(:) > 0 & ~bar.floor;
bar.ch = (1:512)';

%% Sparse noise 2024 (V4 arrays 9-12)
Q = load(fullfile(BONAT, 'BO_nat_RFs_Sparsenoise.mat'));
P = load(fullfile(BONAT, 'BO_nat_normMUA_Sparsenoise.mat'), 'gridx', 'gridy', 'pixperdeg');
ppdS = P.pixperdeg;
sn24.ch = (513:768)';
sn24.c  = (Q.params(:, 1) + 1i * Q.params(:, 2)) / ppdS;
sn24.sz = 2.355 * mean(abs(Q.params(:, 3:4)), 2) / ppdS;
sn24.rs = Q.rs(:);
sn24.paolo = ismember(sn24.ch, Q.final_chns);
gx = [min(P.gridx) max(P.gridx)] / ppdS; gy = [min(P.gridy) max(P.gridy)] / ppdS;
sn24.box = [gx gy];
inGrid = real(sn24.c) >= gx(1) & real(sn24.c) <= gx(2) & imag(sn24.c) >= gy(1) & imag(sn24.c) <= gy(2);
sn24.keep = sn24.rs >= RS_SN24 & inGrid & sn24.sz > 0;

%% THINGS and Maureen 2025
T = load_rf_N('things');
M = load_rf_N('sn');

%% Figure
arr = ceil((1:1024)' / 64);
cmapV1 = lines(8); cmapV4 = [0.20 0.45 0.75; 0.30 0.65 0.35; 0.85 0.45 0.10; 0.60 0.25 0.65];
f = figure('Color', 'w', 'Position', [50 50 1700 1050]);
tl = tiledlayout(3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');

V1 = (1:512)'; V4 = (513:768)';
% ---- row 1: V1
nexttile; drawBoxes(bar.box(bar.keep, :), arr(bar.keep), cmapV1); drawWin(win, 'bar sweep');
title(sprintf('Bar sweep 2024 (V1), n = %d', sum(bar.keep))); fmt([-3 9], [-9 3]);
nexttile; drawCirc(T.c(V1(T.keep(V1))), T.sz(V1(T.keep(V1))), arr(V1(T.keep(V1))), cmapV1);
title(sprintf('THINGS (V1), n = %d', sum(T.keep(V1)))); fmt([-3 9], [-9 3]);
nexttile; drawCirc(M.c(V1(M.keep(V1))), M.sz(V1(M.keep(V1))), arr(V1(M.keep(V1))), cmapV1); drawWin(M.box, 'SN grid');
title(sprintf('Sparse noise 2025, Maureen (V1), n = %d', sum(M.keep(V1)))); fmt([-3 9], [-9 3]);
nexttile; S1 = scatterCmp({bar, T, M}, {'Bar 2024', 'THINGS', 'SN 2025'}, V1, [1 2; 1 3; 2 3]);
title('V1 centre agreement (x filled, y open)');
% ---- row 2: V4
k4 = sn24.keep;
nexttile; drawCirc(sn24.c(k4), sn24.sz(k4), arr(sn24.ch(k4)) - 8, cmapV4); drawWin(sn24.box, 'SN grid');
title(sprintf('Sparse noise 2024, Paolo (V4), n = %d', sum(k4))); fmt([-6 10], [-10 6]);
nexttile; drawCirc(T.c(V4(T.keep(V4))), T.sz(V4(T.keep(V4))), arr(V4(T.keep(V4))) - 8, cmapV4);
title(sprintf('THINGS (V4), n = %d', sum(T.keep(V4)))); fmt([-6 10], [-10 6]);
nexttile; drawCirc(M.c(V4(M.keep(V4))), M.sz(V4(M.keep(V4))), arr(V4(M.keep(V4))) - 8, cmapV4); drawWin(M.box, 'SN grid');
title(sprintf('Sparse noise 2025, Maureen (V4), n = %d', sum(M.keep(V4)))); fmt([-6 10], [-10 6]);
sn24full = struct('c', nan(1024,1), 'sz', nan(1024,1), 'keep', false(1024,1));
sn24full.c(V4) = sn24.c; sn24full.sz(V4) = sn24.sz; sn24full.keep(V4) = sn24.keep;
barfull = struct('c', nan(1024,1), 'sz', nan(1024,1), 'keep', false(1024,1));
barfull.c(V1) = bar.c; barfull.sz(V1) = bar.sz; barfull.keep(V1) = bar.keep;
nexttile; S4 = scatterCmp({sn24full, T, M}, {'SN 2024', 'THINGS', 'SN 2025'}, V4, [1 2; 1 3; 2 3]);
title('V4 centre agreement (x filled, y open)');
% ---- row 3: size vs eccentricity and channel-wise sizes
srcs = {barfull, sn24full, T, M}; names = {'Bar 2024', 'SN 2024 (Paolo)', 'THINGS', 'SN 2025 (Maureen)'};
cols = [0.85 0.33 0.10; 0.47 0.67 0.19; 0.20 0.20 0.20; 0.00 0.45 0.74];
nexttile; hold on; for s = [1 3 4], k = V1(srcs{s}.keep(V1)); scatter(abs(srcs{s}.c(k)), srcs{s}.sz(k), 10, cols(s,:), 'filled', 'MarkerFaceAlpha', .5); end
legend(names([1 3 4]), 'Location', 'northwest', 'Box', 'off'); xlabel('eccentricity (deg)'); ylabel('size, FWHM-equivalent (deg)'); title('V1 size vs eccentricity'); xlim([0 10]); ylim([0 6]); box off
nexttile; hold on; for s = [2 3 4], k = V4(srcs{s}.keep(V4)); scatter(abs(srcs{s}.c(k)), srcs{s}.sz(k), 10, cols(s,:), 'filled', 'MarkerFaceAlpha', .5); end
legend(names([2 3 4]), 'Location', 'northwest', 'Box', 'off'); xlabel('eccentricity (deg)'); ylabel('size, FWHM-equivalent (deg)'); title('V4 size vs eccentricity'); xlim([0 10]); ylim([0 10]); box off
nexttile; hold on; Z1 = sizeCmp(barfull, T, V1, cols(1,:)); Z2 = sizeCmp(sn24full, T, V4, cols(2,:)); Z3 = sizeCmp(M, T, [V1; V4], cols(4,:));
plot([0 10], [0 10], 'k:'); xlabel('THINGS size (deg)'); ylabel('other method size (deg)'); axis square; xlim([0 8]); ylim([0 8]); box off
legend({sprintf('Bar V1 (n=%d, ratio %.2f)', Z1.n, Z1.ratio), sprintf('SN24 V4 (n=%d, ratio %.2f)', Z2.n, Z2.ratio), sprintf('SN25 V1+V4 (n=%d, ratio %.2f)', Z3.n, Z3.ratio)}, 'Location', 'northwest', 'Box', 'off');
title('Size per channel vs THINGS (median ratio)');
nexttile; axis off;
txt = {'\bfHow each map was made\rm', ...
    '\bfBar sweep 2024\rm: white bar 0.33\circ x 10\circ, 10\circ/s, 1 s, 4 dirs,', '   grey bg, centred (3,-3)\circ; 1-D Gaussian on MUA per dir,', '   edges = \mu \pm 1.95\sigma; opposite dirs averaged (latency cancels)', ...
    '\bfSparse noise 2024\rm: 1\circ white squares on black, 5/frame,', '   200 ms on/off, 21x21 grid at (5.5,-5.5)\circ; MUA 0-250 ms;', '   2-D oriented Gaussian (fminsearch)', ...
    '\bfTHINGS\rm: fits from natural-image responses (28.9 px/deg)', ...
    '\bfSparse noise 2025\rm: Maureen, grid -4.5..15.5 x -14.5..4.5\circ', '', ...
    sprintf('Selection: bar SNR > %g & all 4 dirs sig.; SN24 fit r \\geq %.1f in grid;', SNR_BAR, RS_SN24), '   THINGS |x|,|y| \leq 200 px; SN25 r^2 \geq 0.5, ecc \leq 12\circ', ...
    'Sizes: Gaussian FWHM = 2.355\sigma; bar box x 2.355/3.9'};
text(0, 1, txt, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 9);
title(tl, 'Monkey N: RF maps from bar sweeps, sparse noise and THINGS (x right, y up, deg)');
exportgraphics(f, fullfile(OUT, 'rf_methods_N.png'), 'Resolution', 150);
savefig(f, fullfile(OUT, 'rf_methods_N.fig'));

%% Stats table
fprintf('\n=== Centre agreement (median |dc| deg, r_x, r_y, n) ===\n');
printCmp('V1', S1, {'Bar 2024', 'THINGS', 'SN 2025'}, [1 2; 1 3; 2 3]);
printCmp('V4', S4, {'SN 2024', 'THINGS', 'SN 2025'}, [1 2; 1 3; 2 3]);
fprintf('\n=== Sizes (median FWHM-eq deg) ===\n');
fprintf('V1: bar %.2f (raw box %.2f), THINGS %.2f, SN25 %.2f\n', median(bar.sz(bar.keep)), median(B.RF.szdeg(bar.keep)), median(T.sz(V1(T.keep(V1)))), median(M.sz(V1(M.keep(V1)))));
fprintf('V4: SN24 %.2f, THINGS %.2f, SN25 %.2f\n', median(sn24.sz(k4)), median(T.sz(V4(T.keep(V4)))), median(M.sz(V4(M.keep(V4)))));
fprintf('Size ratio to THINGS (median): bar V1 %.2f, SN24 V4 %.2f, SN25 %.2f\n', Z1.ratio, Z2.ratio, Z3.ratio);
fprintf('\nKept per array, bar V1: %s\n', mat2str(accumarray(arr(bar.ch), bar.keep)'));
fprintf('Kept per array, SN24 V4 (9-12): %s; Paolo final_chns per array: %s\n', mat2str(accumarray(arr(sn24.ch) - 8, sn24.keep)'), mat2str(accumarray(arr(sn24.ch) - 8, sn24.paolo)'));
fprintf('Bar: %d channels removed for sigma at floor (of %d passing SNR)\n', sum(bar.floor & B.SNR(:) > SNR_BAR), sum(B.SNR(:) > SNR_BAR));
sxy = abs(Q.params(:, 3:4)) / ppdS;
fprintf('SN24 sigma (deg) of kept: median %.2f, IQR %.2f-%.2f; |sigma-1| < 0.15 deg in %d/%d (start value = 1 deg)\n', median(sxy(k4,:), 'all'), prctile(sxy(k4,:), 25, 'all'), prctile(sxy(k4,:), 75, 'all'), sum(all(abs(sxy(k4,:) - 1) < 0.15, 2)), sum(k4));
fprintf('Bar window x %.1f..%.1f, y %.1f..%.1f deg; SN24 grid x %.1f..%.1f, y %.1f..%.1f deg\n', win, sn24.box);
save(fullfile(OUT, 'rf_methods_N.mat'), 'bar', 'sn24', 'win', 'S1', 'S4', 'Z1', 'Z2', 'Z3');

%% helpers
function fmt(xl, yl)
axis equal; xlim(xl); ylim(yl); hold on; plot(0, 0, 'k+', 'MarkerSize', 8, 'LineWidth', 1.2);
xline(0, ':', 'Color', [.6 .6 .6]); yline(0, ':', 'Color', [.6 .6 .6]); xlabel('x (deg)'); ylabel('y (deg)'); box on
end
function drawWin(b, lbl)
hold on; rectangle('Position', [b(1) b(3) b(2)-b(1) b(4)-b(3)], 'LineStyle', '--', 'EdgeColor', [.5 .5 .5]);
text(b(1), b(4), [' ' lbl], 'VerticalAlignment', 'top', 'FontSize', 7, 'Color', [.4 .4 .4]);
end
function drawBoxes(bx, a, cm)
hold on;
for i = 1:size(bx, 1)
    rectangle('Position', [bx(i,1) bx(i,3) bx(i,2)-bx(i,1) bx(i,4)-bx(i,3)], 'EdgeColor', [cm(a(i),:) .35]);
end
for i = 1:size(bx, 1), plot(mean(bx(i,1:2)), mean(bx(i,3:4)), '.', 'Color', cm(a(i),:), 'MarkerSize', 8); end
end
function drawCirc(c, sz, a, cm)
hold on; t = linspace(0, 2*pi, 60);
for i = 1:numel(c)
    plot(real(c(i)) + sz(i)/2*cos(t), imag(c(i)) + sz(i)/2*sin(t), 'Color', [cm(a(i),:) .35]);
end
for i = 1:numel(c), plot(real(c(i)), imag(c(i)), '.', 'Color', cm(a(i),:), 'MarkerSize', 8); end
end
function S = scatterCmp(src, nm, chs, pairs)
hold on; pc = [0.85 0.33 0.10; 0.00 0.45 0.74; 0.47 0.67 0.19]; S = struct([]); h = gobjects(0); lg = {};
for p = 1:size(pairs, 1)
    A = src{pairs(p,1)}; Bq = src{pairs(p,2)};
    k = chs(A.keep(chs) & Bq.keep(chs));
    S(p).n = numel(k); S(p).dc = median(abs(A.c(k) - Bq.c(k)));
    if numel(k) > 2
        S(p).rx = corr(real(A.c(k)), real(Bq.c(k))); S(p).ry = corr(imag(A.c(k)), imag(Bq.c(k)));
    else, S(p).rx = NaN; S(p).ry = NaN; end
    h(end+1) = scatter(real(Bq.c(k)), real(A.c(k)), 12, pc(p,:), 'filled', 'MarkerFaceAlpha', .6); %#ok<AGROW>
    scatter(imag(Bq.c(k)), imag(A.c(k)), 12, pc(p,:), 'MarkerEdgeAlpha', .6);
    lg{end+1} = sprintf('%s vs %s (n=%d, |dc| %.1f\\circ)', nm{pairs(p,1)}, nm{pairs(p,2)}, S(p).n, S(p).dc); %#ok<AGROW>
end
plot([-15 15], [-15 15], 'k:'); axis square; xlim([-12 12]); ylim([-12 12]); xlabel('2nd method (deg)'); ylabel('1st method (deg)');
legend(h, lg, 'Location', 'northwest', 'Box', 'off', 'FontSize', 7); box off
end
function Z = sizeCmp(A, T, chs, col)
k = chs(A.keep(chs) & T.keep(chs));
scatter(T.sz(k), A.sz(k), 10, col, 'filled', 'MarkerFaceAlpha', .5);
Z.n = numel(k); Z.ratio = median(A.sz(k) ./ T.sz(k)); Z.r = corr(T.sz(k), A.sz(k));
end
function printCmp(area, S, nm, pairs)
for p = 1:size(pairs, 1)
    fprintf('%s %-9s vs %-9s: |dc| %.2f deg, r_x %.2f, r_y %.2f, n %d\n', area, nm{pairs(p,1)}, nm{pairs(p,2)}, S(p).dc, S(p).rx, S(p).ry, S(p).n);
end
end
