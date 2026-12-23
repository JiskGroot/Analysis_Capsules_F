function rf_methods_grid(MONKEY)
% RF_METHODS_GRID  RF maps, areas in rows and mapping methods in columns, plus a
% size-vs-eccentricity column. Panel style of compare_rf_methods_N.m (thin
% outlines + centre dots, no medians). rf_methods_grid('N') or ('F').
%   N: bar sweep 2024 + sparse noise 2024 (Paolo), THINGS, sparse noise 2025 (Maureen)
%   F: THINGS and sparse noise 2024 (Maureen); no bar sweep found for Figaro.
% Outputs: results/rf_methods/rf_methods_grid_style2_<M>.png/.pdf/.fig/.mat
% Selection for N as in compare_rf_methods_N.m. For F the position limits are
% wider, because array 1 really lies at ~11 deg: THINGS |x|,|y| <= 400 px (the
% broken array-1 fits start at 1,740 px) and sparse noise ecc <= 14 deg.
% THINGS px/deg = THINGS-session geometry: N 28.9, F 26.9 (F checked against
% sparse noise 2024: channel slope V1+V4 24.5-26.3, size ratio 26.8).

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = fullfile(ROOT, 'results', 'rf_methods'); if ~exist(OUT, 'dir'), mkdir(OUT); end
addpath(fullfile(ROOT, 'Analysis_Capsules-main', 'analyses', 'dataset_pooling'));
arr = ceil((1:1024)' / 64);
cBar = [0.85 0.33 0.10]; cSNP = [0.47 0.67 0.19]; cTH = [0.20 0.20 0.20]; cSNM = [0.00 0.45 0.74];

switch upper(MONKEY)
    case 'N'
        [bar, sn24] = load_paolo_N();
        T = pack(load_rf_N('things')); M = pack(load_rf_N('sn'));
        meth = {bar, sn24, T, M};
        mname = {'Bar sweep 2024, Paolo', 'Sparse noise 2024, Paolo', 'THINGS', 'Sparse noise 2025, Maureen'};
        mcol = [cBar; cSNP; cTH; cSNM];
        areas = {'V1', 1:8, [-3 9], [-9 3], 10; 'V4', 9:12, [-6 10], [-10 6], 14; 'IT', 13:16, [-9 13], [-13 9], 18};
    case 'F'
        meth = load_F(ROOT);
        mname = {'THINGS', 'Sparse noise 2024, Maureen'};
        mcol = [cTH; cSNM];
        areas = {'V1', 1:8, [-4 16], [-11 9], 18; 'V4', 14:16, [-5 9], [-9 5], 12; 'IT', 9:13, [-10 12], [-13 9], 26};
    otherwise, error('MONKEY must be N or F');
end
nM = numel(meth);
pal = [lines(7); 0.55 0.55 0.55];                               % 8 distinct V1 arrays
palHi = [0.20 0.45 0.75; 0.30 0.65 0.35; 0.85 0.45 0.10; 0.60 0.25 0.65; 0.35 0.35 0.35];

f = figure('Color', 'w', 'Position', [30 30 430*(nM+1) 1230]);
tl = tiledlayout(3, nM+1, 'TileSpacing', 'compact', 'Padding', 'compact');
S = struct(); th = linspace(0, 2*pi, 60);
for a = 1:3
    A = areas{a,2}; chA = find(ismember(arr, A)); xl = areas{a,3}; yl = areas{a,4};
    if a == 1, cm = pal; else, cm = palHi; end
    for m = 1:nM
        R = meth{m}; nexttile; hold on
        k = chA(R.keep(chA)); ai = arr(k) - A(1) + 1;
        S(a,m).area = areas{a,1}; S(a,m).method = mname{m}; S(a,m).n = numel(k); %#ok<*AGROW>
        S(a,m).size = median(R.sz(k)); S(a,m).ecc = median(abs(R.c(k)));
        S(a,m).nClipped = sum(real(R.c(k)) < xl(1) | real(R.c(k)) > xl(2) | imag(R.c(k)) < yl(1) | imag(R.c(k)) > yl(2));
        S(a,m).nArr = accumarray(ai, 1, [numel(A) 1])';
        if any(R.mapped(chA))
            for i = 1:numel(k)
                if ~isempty(R.boxes)
                    b = R.boxes(k(i), :);
                    rectangle('Position', [b(1) b(3) b(2)-b(1) b(4)-b(3)], 'EdgeColor', [cm(ai(i),:) .35]);
                else
                    plot(real(R.c(k(i))) + R.sz(k(i))/2*cos(th), imag(R.c(k(i))) + R.sz(k(i))/2*sin(th), 'Color', [cm(ai(i),:) .35]);
                end
            end
            for i = 1:numel(k), plot(real(R.c(k(i))), imag(R.c(k(i))), '.', 'Color', cm(ai(i),:), 'MarkerSize', 8); end
            if ~isempty(R.box)
                b = R.box; rectangle('Position', [b(1) b(3) b(2)-b(1) b(4)-b(3)], 'LineStyle', '--', 'EdgeColor', [.5 .5 .5]);
                text(max(b(1), xl(1)), min(b(4), yl(2)), [' ' R.boxlbl], 'VerticalAlignment', 'top', 'FontSize', 7, 'Color', [.4 .4 .4]);
            end
            title(sprintf('%s (%s), n = %d', mname{m}, areas{a,1}, numel(k)));
        else
            text(mean(xl), yl(1) + .25*diff(yl), 'not mapped', 'HorizontalAlignment', 'center', 'Color', [.5 .5 .5]);
            title(sprintf('%s (%s)', mname{m}, areas{a,1}), 'Color', [.6 .6 .6]);
        end
        plot(0, 0, 'k+', 'MarkerSize', 8, 'LineWidth', 1.2);
        xline(0, ':', 'Color', [.6 .6 .6]); yline(0, ':', 'Color', [.6 .6 .6]);
        axis equal; xlim(xl); ylim(yl); box on; xlabel('x (deg)'); ylabel('y (deg)');
        if m == nM
            h = gobjects(1, numel(A));
            for q = 1:numel(A), h(q) = plot(nan, nan, '.', 'Color', cm(q,:), 'MarkerSize', 16); end
            legend(h, compose('A%d', A), 'Location', 'eastoutside', 'Box', 'off', 'FontSize', 8);
        end
    end
    nexttile; hold on; h = gobjects(0); lb = {}; nOff = 0;
    for m = 1:nM
        R = meth{m}; k = chA(R.keep(chA)); if isempty(k), continue; end
        h(end+1) = scatter(abs(R.c(k)), R.sz(k), 12, mcol(m,:), 'filled', 'MarkerFaceAlpha', .5); lb{end+1} = mname{m};
        nOff = nOff + sum(R.sz(k) > 1.3*areas{a,5});
    end
    xm = max(10, max(abs([xl yl]))); xlim([0 xm]); ylim([0 1.3*areas{a,5}]); axis square; box off
    legend(h, lb, 'Location', 'northeast', 'Box', 'off', 'FontSize', 8);
    xlabel('eccentricity (deg)'); ylabel('size, FWHM-equivalent (deg)'); title([areas{a,1} ' size vs eccentricity']);
    fprintf('%s size panel: %d points above y-limit\n', areas{a,1}, nOff);
end
title(tl, sprintf('Monkey %s: RF maps by area and mapping method (x right, y up, deg)', upper(MONKEY)));
base = fullfile(OUT, ['rf_methods_grid_style2_' upper(MONKEY)]);
exportgraphics(f, [base '.png'], 'Resolution', 150);
exportgraphics(f, [base '.pdf'], 'ContentType', 'vector');
savefig(f, [base '.fig']); save([base '.mat'], 'S', 'mname', 'areas');
for a = 1:3, for m = 1:nM, s = S(a,m); fprintf('%s %-28s n %3d size %5.2f ecc %5.2f outside axes %d per array %s\n', s.area, s.method, s.n, s.size, s.ecc, s.nClipped, mat2str(s.nArr)); end, end
if upper(MONKEY) == 'F'
    for a = 1:3
        k = find(ismember(arr, areas{a,2}) & meth{1}.keep & meth{2}.keep); d = meth{1}.c(k) - meth{2}.c(k);
        fprintf('%s THINGS vs SN: |dc| %.2f deg, r_x %.2f, r_y %.2f, size ratio SN/THINGS %.2f, n %d\n', areas{a,1}, median(abs(d)), ...
            corr(real(meth{1}.c(k)), real(meth{2}.c(k))), corr(imag(meth{1}.c(k)), imag(meth{2}.c(k))), median(meth{2}.sz(k) ./ meth{1}.sz(k)), numel(k));
    end
end
end

function R = empt()
R = struct('c', nan(1024,1), 'sz', nan(1024,1), 'keep', false(1024,1), 'mapped', false(1024,1), 'box', [], 'boxlbl', '', 'boxes', []);
end
function R = pack(Q)
R = empt(); R.c = Q.c; R.sz = Q.sz; R.keep = Q.keep; R.box = Q.box; R.boxlbl = 'SN grid'; R.mapped(:) = true;
end
function meth = load_F(ROOT)
PPD = 26.9; MAXPX = 400; RS_MIN = 0.5; MAXECC = 14;
T = load(fullfile(ROOT, 'data', 'data_mat', 'THINGS_RF1s_F.mat'));
x = double(T.all_centrex(:)); y = double(T.all_centrey(:)); sx = double(T.all_szx(:)); sy = double(T.all_szy(:));
t = empt(); t.mapped(:) = true; t.c = (x + 1i*y) / PPD; t.sz = (sx + sy) / 2 / PPD;
t.keep = isfinite(x) & isfinite(y) & sx > 0 & sy > 0 & abs(x) <= MAXPX & abs(y) <= MAXPX;
Q = load(fullfile(ROOT, 'maureen_mapping', '20240607_monkeyF_sparsenoise_RF.mat'));
s = empt(); s.mapped(:) = true; s.c = Q.RF.gauss_centerx(:) + 1i * Q.RF.gauss_centery(:);
s.sz = 2.355 * (Q.RF.sizex(:) + Q.RF.sizey(:)) / 2;
s.keep = isfinite(s.c) & Q.RF.sizex(:) > 0 & Q.RF.sizey(:) > 0 & Q.RF.rs(:) >= RS_MIN & abs(s.c) <= MAXECC;
s.box = [min(Q.gridx(:)) max(Q.gridx(:)) min(Q.gridy(:)) max(Q.gridy(:))] / Q.RF.pixperdeg; s.boxlbl = 'SN grid';
meth = {t, s};
end
function [bar, sn] = load_paolo_N()
D = '\\vs03\VS03-VandC-3\BO_nat\Passive_fixation\monkeyN\';
B = load(fullfile(D, 'BO_nat_normMUA_barsweep.mat'), 'RF', 'LOG', 'Offs', 'Ons', 'SNR', 'SigDif'); p = B.LOG.Par.PixPerDeg; ch = (1:512)';
bar = empt(); bar.mapped(ch) = true; bar.c(ch) = (B.RF.centrex(:) + 1i * B.RF.centrey(:)) / p; bar.sz(ch) = B.RF.szdeg(:) * 2.355 / 3.9;
bar.keep(ch) = B.SNR(:) > 2 & all(B.SigDif, 2) & isfinite(bar.c(ch)) & B.RF.szdeg(:) > 0 & ~any((B.Offs - B.Ons) / 3.9 <= 0.0105, 2);
bar.box = [B.LOG.RFx + [-1 1] * B.LOG.BarDist/2, B.LOG.RFy + [-1 1] * B.LOG.BarDist/2] / p; bar.boxlbl = 'bar sweep';
bar.boxes = nan(1024, 4); bar.boxes(ch,:) = [min(B.RF.XVEC1,[],2) max(B.RF.XVEC1,[],2) min(B.RF.YVEC1,[],2) max(B.RF.YVEC1,[],2)] / p;
Q = load(fullfile(D, 'BO_nat_RFs_Sparsenoise.mat')); P = load(fullfile(D, 'BO_nat_normMUA_Sparsenoise.mat'), 'gridx', 'gridy', 'pixperdeg');
p = P.pixperdeg; ch = (513:768)'; sn = empt(); sn.mapped(ch) = true;
c = (Q.params(:,1) + 1i * Q.params(:,2)) / p; sn.c(ch) = c; sn.sz(ch) = 2.355 * mean(abs(Q.params(:,3:4)), 2) / p;
b = [min(P.gridx) max(P.gridx) min(P.gridy) max(P.gridy)] / p; sn.box = b; sn.boxlbl = 'SN grid';
sn.keep(ch) = Q.rs(:) >= 0.5 & real(c) >= b(1) & real(c) <= b(2) & imag(c) >= b(3) & imag(c) <= b(4) & sn.sz(ch) > 0;
end
