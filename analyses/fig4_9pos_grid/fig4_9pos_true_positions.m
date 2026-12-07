%% fig4_9pos_true_positions.m
% Monkey F, nat_9pos4: where the targeted RF was designed to land (the 9
% positions) versus where it really landed. The 2024 F generators read the
% RF files with y up, but the files store y down (dataset_pooling/
% rf_frame_check.m), so every stimulus was built around the vertical mirror
% image of the targeted RF.
%   designed RF = median RF of the targeted array, fig4_proj_rf(M, 'design')
%   true RF     = same, fig4_proj_rf(M, 'true') (y flipped)
% Both are mapped into the template frames through the poses of the animals
% (fig4_proj_geometry.m), and classified as crocodile / monkey / both /
% background. Panel a: one configuration (all 9 positions), drawn on the
% image for position 3. Panel b: per designed position, where the true RF
% landed over all configurations.
%
% Inputs (workspace, optional): M ('F'), OUT_DIR
% Output: results/fig4/fig4_9pos_true_positions_<M>.{png,pdf,mat}

if ~exist('M', 'var'), M = 'F'; end
if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];
Gm = load(fullfile(OUT_DIR, sprintf('fig4_proj_geom_%s.mat', M)));
G = Gm.G; tpl = Gm.tpl; HX = Gm.HX; HY = Gm.HY;
rfD = fig4_proj_rf(M, 'design'); rfT = fig4_proj_rf(M, 'true');
COL_D = [0.95 0.80 0.10]; COL_T = [0.85 0.15 0.10];
REG = {'crocodile', 'monkey', 'both', 'background'};
COL_R = [140 71 184; 46 184 84; 120 120 120; 215 215 215] / 255;

% targeted RF per array (median over the array's mapped sites) and RF radius
cD = nan(8, 1); cT = nan(8, 1); rad = nan(8, 1);
for a = unique(G.array)'
    ch = 64 * (a - 1) + (1:64);
    ok = all(isfinite(rfD(ch, :)), 2);
    cD(a) = median(rfD(ch(ok), 1)) + 1i * median(rfD(ch(ok), 2));
    cT(a) = median(rfT(ch(ok), 1)) + 1i * median(rfT(ch(ok), 2));
    F = load([B '_stims' filesep 'monkey' M filesep 'RFs' filesep sprintf('array%d_good_rfs.mat', a)]);
    rad(a) = 38.05 / 44.82 * median(mean([F.szx(:)'; F.szy(:)'])) / 2;
    fprintf('array %d: designed RF (%.0f, %.0f), true RF (%.0f, %.0f) px, radius %.0f px, shift %.0f px = %.2f radii\n', ...
        a, real(cD(a)), imag(cD(a)), real(cT(a)), imag(cT(a)), rad(a), abs(cT(a) - cD(a)), abs(cT(a) - cD(a)) / rad(a));
end

% region of the designed and true RF centre, per geometry (fg 1 rows)
poseM = @(i) struct('a', G.aM(i), 'b', G.bM(i), 'r', G.refl(i));
poseC = @(i) struct('a', G.aC(i), 'b', G.bC(i), 'r', false);
rows = find(G.fg == 1);
regD = zeros(numel(rows), 1); regT = regD; covT = zeros(numel(rows), 2);
[gx, gy] = meshgrid(linspace(-1, 1, 9)); in = gx .^ 2 + gy .^ 2 <= 1; disc = gx(in) + 1i * gy(in);
for j = 1:numel(rows)
    i = rows(j); a = G.array(i);
    regD(j) = region(cD(a), poseM(i), poseC(i), tpl);
    regT(j) = region(cT(a), poseM(i), poseC(i), tpl);
    P = cT(a) + rad(a) * disc;                  % true RF disc: fraction on each animal
    wC = inv_(P, poseC(i)); wM = inv_(P, poseM(i));
    covT(j, :) = [mean(inpolygon(real(wC), imag(wC), real(tpl.wC), imag(tpl.wC))), ...
                  mean(inpolygon(real(wM), imag(wM), real(tpl.wM), imag(tpl.wM)))];
end
pos = G.pos(rows);
tabD = zeros(9, 4); tabT = zeros(9, 4);
for p = 1:9
    for r = 1:4
        tabD(p, r) = mean(regD(pos == p) == r); tabT(p, r) = mean(regT(pos == p) == r);
    end
end
fprintf('\n%d geometries. Region of the RF centre per designed position (designed -> true):\n', numel(rows));
for p = 1:9
    [~, rd] = max(tabD(p, :));
    fprintf('  pos %d (%2d geometries): designed %s %3.0f%%; true: croc %3.0f%%, monkey %3.0f%%, both %3.0f%%, background %3.0f%%\n', ...
        p, sum(pos == p), REG{rd}, 100 * tabD(p, rd), 100 * tabT(p, :));
end

% example configuration: array and rotation shown at all 9 positions
key = [G.array(rows), round(G.angle(rows) * 100)];
[uk, ~, gk] = unique(key, 'rows');
nP = accumarray(gk, pos, [], @(v) numel(unique(v)));
k = find(nP == 9, 1);
ex = rows(gk == k); [~, o] = sort(G.pos(ex)); ex = ex(o);
a = uk(k, 1); q = find(G.pos(ex) == 3);
iq = ex(q);
iq2 = find(G.array == a & abs(G.angle - G.angle(iq)) < 0.01 & G.pos == 3 & G.fg == 2, 1);   % same geometry, fg 2
if isempty(iq2), iq2 = iq; end
I = imread([B '_stims' filesep 'monkey' M filesep '9pos_nat' filesep sprintf('%03d.bmp', G.z(iq2))]);
% positions in image q: designed / true RF of image p, through the monkey pose
PD = zeros(9, 1); PT = PD;
for p = 1:9
    i = ex(p);
    PD(p) = fwd(inv_(cD(a), poseM(i)), poseM(iq));
    PT(p) = fwd(inv_(cT(a), poseM(i)), poseM(iq));
end
toImg = @(z) [real(z) + HX, HY - imag(z)];
outM = toImg(fwd(tpl.wM, poseM(iq))); outC = toImg(fwd(tpl.wC, poseC(iq)));
pd = toImg(PD); pt = toImg(PT);
allp = [pd; pt; outM; outC];
lims = round([min(allp(:, 1)) max(allp(:, 1)) min(allp(:, 2)) max(allp(:, 2))] + [-1 1 -1 1] * (rad(a) + 10));
lims = max(lims, 1); lims([2 4]) = min(lims([2 4]), [size(I, 2) size(I, 1)]);

%% figure
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18.3 8.2], ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', 7, 'DefaultTextFontSize', 7);
ax = axes(fig, 'Units', 'centimeters', 'Position', [0.2 0.4 8.6 7]);
image(ax, I); axis(ax, 'image', 'off'); hold(ax, 'on');
set(ax, 'XLim', lims(1:2), 'YLim', lims(3:4));
plot(ax, outM([1:end 1], 1), outM([1:end 1], 2), ':', 'Color', [1 1 1] * 0.2, 'LineWidth', 0.4);
th = linspace(0, 2 * pi, 60);
for p = 1:9
    plot(ax, [pd(p, 1) pt(p, 1)], [pd(p, 2) pt(p, 2)], '-', 'Color', [1 1 1 0.8], 'LineWidth', 0.6);
    plot(ax, pd(p, 1) + rad(a) * cos(th), pd(p, 2) + rad(a) * sin(th), '--', 'Color', COL_D, 'LineWidth', 0.7);
    plot(ax, pt(p, 1) + rad(a) * cos(th), pt(p, 2) + rad(a) * sin(th), '-', 'Color', COL_T, 'LineWidth', 0.9);
    text(ax, pd(p, 1), pd(p, 2), num2str(p), 'Color', COL_D, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
    text(ax, pt(p, 1), pt(p, 2), num2str(p), 'Color', COL_T, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
end
title(ax, {sprintf('Monkey %s, array %d, rotation %.1f%s: image for position 3', M, a, uk(k, 2) / 100, char(176)), ...
    'yellow dashed = designed RF positions, red = true RF positions'}, 'FontWeight', 'normal');

ax = axes(fig, 'Units', 'centimeters', 'Position', [10.4 1.2 7.4 5.8]); hold(ax, 'on');
hb = bar(ax, 1:9, 100 * tabT, 'stacked', 'BarWidth', 0.75, 'EdgeColor', 'none');
for r = 1:4, hb(r).FaceColor = COL_R(r, :); end
for p = 1:9
    [~, rd] = max(tabD(p, :));
    text(ax, p, 103, REG{rd}(1), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', COL_R(rd, :) * 0.8, ...
        'FontWeight', 'bold');
end
set(ax, 'XTick', 1:9, 'YLim', [0 112], 'YTick', 0:25:100, 'TickDir', 'out', 'Box', 'off');
xlabel(ax, 'Designed position'); ylabel(ax, 'True RF centre on (% of configurations)');
legend(ax, hb, REG, 'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 6);
title(ax, 'Letters: designed region (c, m, b = background)', 'FontWeight', 'normal', 'FontSize', 6);

tag = sprintf('fig4_9pos_true_positions_%s', M);
exportgraphics(fig, fullfile(OUT_DIR, [tag '.png']), 'Resolution', 250);
exportgraphics(fig, fullfile(OUT_DIR, [tag '.pdf']), 'ContentType', 'vector');
close(fig);
save(fullfile(OUT_DIR, [tag '.mat']), 'cD', 'cT', 'rad', 'tabD', 'tabT', 'regD', 'regT', 'covT', 'pos', 'rows', 'REG');
fprintf('saved %s\n', tag);

function r = region(c, pm, pc, tpl)
wC = inv_(c, pc); wM = inv_(c, pm);
onC = inpolygon(real(wC), imag(wC), real(tpl.wC), imag(tpl.wC));
onM = inpolygon(real(wM), imag(wM), real(tpl.wM), imag(tpl.wM));
if onC && onM, r = 3; elseif onC, r = 1; elseif onM, r = 2; else, r = 4; end
end

function p = fwd(w, ps)
if ps.r, w = conj(w); end
p = ps.a * w + ps.b;
end

function w = inv_(p, ps)
w = (p - ps.b) / ps.a;
if ps.r, w = conj(w); end
end
