% RF_METHODS_GRID_N  Monkey N RF maps: areas in rows (V1, V4, IT), methods in columns
% (bar sweep 2024, sparse noise 2024 Paolo, THINGS, sparse noise 2025 Maureen),
% plus a last column with size vs eccentricity per method.
% Same axes within a row; dashed box = area of the screen each method stimulated.
% Selection and units as in compare_rf_methods_N.m (see that header for methods).
% Areas (code split): V1 arrays 1-8, V4 9-12, IT 13-16.

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
BONAT = '\\vs03\VS03-VandC-3\BO_nat\Passive_fixation\monkeyN\';
OUT = fullfile(ROOT, 'results', 'rf_methods'); if ~exist(OUT, 'dir'), mkdir(OUT); end
addpath(fullfile(ROOT, 'Analysis_Capsules-main', 'analyses', 'dataset_pooling'));
SNR_BAR = 2; RS_SN24 = 0.5;

%% Load all four methods onto 1024 channels: c (deg, complex), sz (FWHM-eq deg), keep, box
E = @() struct('c', nan(1024,1), 'sz', nan(1024,1), 'keep', false(1024,1), 'box', [], 'mapped', false(1024,1));
% bar sweep 2024 (ch 1-512)
B = load(fullfile(BONAT, 'BO_nat_normMUA_barsweep.mat')); p = B.LOG.Par.PixPerDeg;
bar = E(); ch = (1:512)';
bar.c(ch) = (B.RF.centrex(:) + 1i * B.RF.centrey(:)) / p;
bar.sz(ch) = B.RF.szdeg(:) * 2.355 / 3.9;
sigB = (B.Offs - B.Ons) / 3.9;
bar.keep(ch) = B.SNR(:) > SNR_BAR & all(B.SigDif, 2) & isfinite(bar.c(ch)) & B.RF.szdeg(:) > 0 & ~any(sigB <= 0.0105, 2);
bar.box = [B.LOG.RFx + [-1 1] * B.LOG.BarDist/2, B.LOG.RFy + [-1 1] * B.LOG.BarDist/2] / p;
bar.mapped(ch) = true;
bar.boxes = nan(1024, 4);
bar.boxes(ch, :) = [min(B.RF.XVEC1, [], 2) max(B.RF.XVEC1, [], 2) min(B.RF.YVEC1, [], 2) max(B.RF.YVEC1, [], 2)] / p;
% sparse noise 2024 (ch 513-768)
Q = load(fullfile(BONAT, 'BO_nat_RFs_Sparsenoise.mat'));
P = load(fullfile(BONAT, 'BO_nat_normMUA_Sparsenoise.mat'), 'gridx', 'gridy', 'pixperdeg'); p = P.pixperdeg;
sn24 = E(); ch = (513:768)';
sn24.c(ch) = (Q.params(:,1) + 1i * Q.params(:,2)) / p;
sn24.sz(ch) = 2.355 * mean(abs(Q.params(:,3:4)), 2) / p;
sn24.box = [min(P.gridx) max(P.gridx) min(P.gridy) max(P.gridy)] / p;
inG = real(sn24.c(ch)) >= sn24.box(1) & real(sn24.c(ch)) <= sn24.box(2) & imag(sn24.c(ch)) >= sn24.box(3) & imag(sn24.c(ch)) <= sn24.box(4);
sn24.keep(ch) = Q.rs(:) >= RS_SN24 & inG & sn24.sz(ch) > 0;
sn24.mapped(ch) = true;
% THINGS and Maureen
T0 = load_rf_N('things'); things = E(); things.c = T0.c; things.sz = T0.sz; things.keep = T0.keep; things.mapped(:) = true;
M0 = load_rf_N('sn');     sn25 = E();   sn25.c = M0.c;   sn25.sz = M0.sz;   sn25.keep = M0.keep;   sn25.box = M0.box; sn25.mapped(:) = true;

meth  = {bar, sn24, things, sn25};
mname = {'Bar sweep 2024 (Paolo)', 'Sparse noise 2024 (Paolo)', 'THINGS', 'Sparse noise 2025 (Maureen)'};
mshort = {'Bar 2024', 'SN 2024', 'THINGS', 'SN 2025'};
mcol  = [0.85 0.33 0.10; 0.47 0.67 0.19; 0.25 0.25 0.25; 0.00 0.45 0.74];
areas = {'V1', 1:8, [-3 9], [-9 3]; 'V4', 9:12, [-6 10], [-10 6]; 'IT', 13:16, [-9 13], [-13 9]};
arr = ceil((1:1024)' / 64);

%% Figure
f = figure('Color', 'w', 'Position', [30 30 2000 1250]);
tl = tiledlayout(3, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
S = struct();
for a = 1:3
    chA = find(ismember(arr, areas{a,2}));
    xl = areas{a,3}; yl = areas{a,4};
    pal8 = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.93 0.69 0.13; 0.49 0.18 0.56; 0.47 0.67 0.19; 0.30 0.75 0.93; 0.64 0.08 0.18; 0.55 0.55 0.55];
    acm = pal8(1:numel(areas{a,2}), :);
    for m = 1:4
        R = meth{m}; ax = nexttile; hold on
        k = chA(R.keep(chA));
        S(a,m).n = numel(k); S(a,m).sz = median(R.sz(k)); S(a,m).ecc = median(abs(R.c(k)));
        S(a,m).c = median(real(R.c(k))) + 1i * median(imag(R.c(k)));
        if ~any(R.mapped(chA))
            text(mean(xl), mean(yl), {'not mapped', 'in this area'}, 'HorizontalAlignment', 'center', 'Color', [.5 .5 .5], 'FontSize', 11);
        else
            ai = arr(k) - areas{a,2}(1) + 1;
            t = linspace(0, 2*pi, 60);
            for i = 1:numel(k)
                if m == 1
                    b = R.boxes(k(i), :);
                    rectangle('Position', [b(1) b(3) b(2)-b(1) b(4)-b(3)], 'EdgeColor', [acm(ai(i),:) .3]);
                else
                    plot(real(R.c(k(i))) + R.sz(k(i))/2*cos(t), imag(R.c(k(i))) + R.sz(k(i))/2*sin(t), 'Color', [acm(ai(i),:) .3]);
                end
            end
            for i = 1:numel(k), plot(real(R.c(k(i))), imag(R.c(k(i))), '.', 'Color', acm(ai(i),:), 'MarkerSize', 7); end
            % median RF per array (thick)
            for q = 1:numel(areas{a,2})
                kq = k(ai == q); if numel(kq) < 3, continue; end
                cq = median(real(R.c(kq))) + 1i * median(imag(R.c(kq))); sq = median(R.sz(kq));
                plot(real(cq) + sq/2*cos(t), imag(cq) + sq/2*sin(t), 'Color', acm(q,:), 'LineWidth', 2.2);
            end
            if ~isempty(R.box)
                bx = R.box; rectangle('Position', [bx(1) bx(3) bx(2)-bx(1) bx(4)-bx(3)], 'LineStyle', '--', 'EdgeColor', [.45 .45 .45]);
            end
            nMap = sum(R.mapped(chA));
            text(0.02, 0.02, sprintf('n = %d / %d\nmedian size %.1f\\circ, ecc %.1f\\circ', numel(k), nMap, S(a,m).sz, S(a,m).ecc), ...
                'Units', 'normalized', 'VerticalAlignment', 'bottom', 'FontSize', 8, 'BackgroundColor', [1 1 1 .7]);
        end
        plot(0, 0, 'k+', 'MarkerSize', 8, 'LineWidth', 1.2); xline(0, ':', 'Color', [.7 .7 .7]); yline(0, ':', 'Color', [.7 .7 .7]);
        axis equal; xlim(xl); ylim(yl); box on; ax.FontSize = 8; ax.Clipping = 'on';
        if a == 1, title(mname{m}, 'FontSize', 11, 'Color', mcol(m,:)); end
        if m == 1, ylabel(sprintf('\\bf%s\\rm   (arrays %d-%d)\ny (deg)', areas{a,1}, areas{a,2}(1), areas{a,2}(end)), 'FontSize', 10); end
        if a == 3, xlabel('x (deg)'); end
        if m == 4 % array legend
            hl = gobjects(0); lb = {};
            for q = 1:numel(areas{a,2}), hl(end+1) = plot(nan, nan, '-', 'Color', acm(q,:), 'LineWidth', 2); lb{end+1} = sprintf('A%d', areas{a,2}(q)); end %#ok<AGROW,SAGROW>
            legend(hl, lb, 'Location', 'eastoutside', 'Box', 'off', 'FontSize', 7);
        end
    end
    % summary column: size vs eccentricity, all methods
    ax = nexttile; hold on; hm = gobjects(0); lb = {};
    for m = 1:4
        R = meth{m}; k = chA(R.keep(chA)); if isempty(k), continue; end
        scatter(abs(R.c(k)), R.sz(k), 9, mcol(m,:), 'filled', 'MarkerFaceAlpha', .35);
        hm(end+1) = plot(S(a,m).ecc, S(a,m).sz, 'o', 'MarkerSize', 10, 'MarkerFaceColor', mcol(m,:), 'MarkerEdgeColor', 'k', 'LineWidth', 1); %#ok<AGROW>
        lb{end+1} = sprintf('%s (n=%d)', mshort{m}, numel(k)); %#ok<AGROW>
    end
    legend(hm, lb, 'Location', 'northwest', 'Box', 'off', 'FontSize', 8);
    xlabel('eccentricity (deg)'); ylabel('RF size, FWHM-eq (deg)'); box off; ax.FontSize = 8;
    ymax = [6 10 16]; xlim([0 max(abs([xl yl]))]); ylim([0 ymax(a)]);
    if a == 1, title('Size vs eccentricity (big dot = median)', 'FontSize', 11); end
end
title(tl, 'Monkey N receptive fields by area (rows) and mapping method (columns)   |   thin = channels, thick = array median, dashed = stimulated region, + = fixation', 'FontSize', 11);
exportgraphics(f, fullfile(OUT, 'rf_methods_grid_N.png'), 'Resolution', 150);
exportgraphics(f, fullfile(OUT, 'rf_methods_grid_N.pdf'), 'ContentType', 'vector');
savefig(f, fullfile(OUT, 'rf_methods_grid_N.fig'));

%% Table: per area x method, plus centre shift vs THINGS on shared channels
fprintf('\n%-4s %-9s %5s %8s %8s %16s %14s\n', 'area', 'method', 'n', 'size', 'ecc', 'median centre', 'dc vs THINGS');
for a = 1:3
    chA = find(ismember(arr, areas{a,2}));
    for m = 1:4
        R = meth{m}; if S(a,m).n == 0, fprintf('%-4s %-9s %5d   (not mapped / none kept)\n', areas{a,1}, mshort{m}, 0); continue; end
        k = chA(R.keep(chA) & things.keep(chA));
        dc = median(abs(R.c(k) - things.c(k)));
        fprintf('%-4s %-9s %5d %8.2f %8.2f   (%5.2f,%6.2f) %10.2f (n=%d)\n', areas{a,1}, mshort{m}, S(a,m).n, S(a,m).sz, S(a,m).ecc, real(S(a,m).c), imag(S(a,m).c), dc, numel(k));
    end
end
save(fullfile(OUT, 'rf_methods_grid_N.mat'), 'S', 'mshort', 'areas');
