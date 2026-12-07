%% animals_gap_examples.m
% Example pictures for animals_gap.m (run that first): Nilson V1 RF centres on the real bitmap,
% coloured by the label each RF gets in that picture (RF centre rule):
%   green on T (crocodile), purple on D (monkey), orange between, yellow outer side of T,
%   light blue outer side of D, white = not used (beyond the open side of the angle / pocket)
% Dotted line = joint convex hull of both animals; thin circle = RF disc (radius).
% Rows: grey (comp_nat), scene (comp_back100). Per row: most outer-side-of-T RFs, most between RFs,
% then the 2 pictures with the most mixed labels (each layout once).
% Output: results/dataset_pooling/gap/animals_gap/ag_examples_N_V1.png/.pdf

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = fullfile(ROOT, 'results', 'dataset_pooling'); CACHE = fullfile(OUT, 'sameobj', 'cache');
OUTD = fullfile(OUT, 'gap', 'animals_gap');
L_ = load(fullfile(OUTD, 'ag_obs.mat'), 'ALL'); ALL = L_.ALL;
M = 'N'; ppd = 25.86; AREA = 1;
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62]; CB = [0.93 0.52 0.10]; CO = [0.98 0.85 0.10]; CO5 = [0.55 0.85 0.95];
COL = {CO, CT, CB, CD, CO5}; LBL = {'outer side of T', 'on T', 'between', 'on D', 'outer side of D'};
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
BGL = {'grey (comp\_nat)', 'scene (comp\_back100)'};
fig = figure('Units', 'centimeters', 'Position', [1 1 30 18.6], 'Color', 'w', 'Visible', 'off');
for k = 1:2
    Y = ALL{1, k}; q = Y(Y.area == AREA, :); ds = char(q.ds(1));
    [g, kk] = findgroups(q(:, {'pic', 'bk'}));
    nO = splitapply(@(c) nnz(c == 1), q.cls, g); nB = splitapply(@(c) nnz(c == 3), q.cls, g);
    % one picture with most outer-side RFs, one with most between RFs, two with the most mixed labels;
    % each layout only once (city and jungle versions of a picture share the layout)
    nC = splitapply(@(c) sum(accumarray(c + 1, 1, [6 1]) >= 10) * 1000 + sort2(c), q.cls, g);
    [~, o1] = sort(nO, 'descend'); [~, o2] = sort(nB, 'descend'); [~, o3] = sort(nC, 'descend');
    sel = o1(1); used = kk.pic(sel);
    for o_ = {o2, o3, o3}
        oo = o_{1}; oo = oo(~ismember(kk.pic(oo), used)); sel(end + 1, 1) = oo(1); used(end + 1) = kk.pic(oo(1)); %#ok<AGROW>
    end
    Dk = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = Dk.Dk; s = Dk.site;
    keep = find(s.snr >= -inf & ~s.noisy); zAll = s.c(keep); rAll = s.r(keep);
    for e = 1:4
        pic = kk.pic(sel(e)); bk = kk.bk(sel(e));
        [I, pC, pM] = loadpic(M, ds, pic, bk, Dk, CACHE, OUT);
        r_ = q.pic == pic & q.bk == bk; z = zAll(q.site(r_)); rr = rAll(q.site(r_)); c = q.cls(r_);
        ax = axes(fig, 'Units', 'centimeters', 'Position', [0.6 + (e - 1) * 7.2, 10.2 - (k - 1) * 8.2, 6.8, 6.8]); hold(ax, 'on');
        if ~isempty(I), image(ax, 'XData', (1:size(I, 2)) - size(I, 2) / 2, 'YData', size(I, 1) / 2 - (1:size(I, 1)), 'CData', I); end
        pb = [pC; pM]; kh = convhull(real(pb), imag(pb));
        plot(ax, real(pb(kh)), imag(pb(kh)), ':', 'Color', [1 1 1], 'LineWidth', 1.0);
        plot(ax, real([pC; pC(1)]), imag([pC; pC(1)]), '-', 'Color', CT, 'LineWidth', 1.4);
        plot(ax, real([pM; pM(1)]), imag([pM; pM(1)]), '-', 'Color', CD, 'LineWidth', 1.4);
        th = exp(1i * linspace(0, 2 * pi, 40));
        for i = 1:numel(z)
            if c(i) == 0, cc = [1 1 1]; else, cc = COL{c(i)}; end
            plot(ax, real(z(i) + rr(i) * th), imag(z(i) + rr(i) * th), '-', 'Color', [cc 0.35], 'LineWidth', 0.4);
        end
        u0 = c == 0; scatter(ax, real(z(u0)), imag(z(u0)), 14, 'w', 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.3);
        for cl = [4 2 5 1 3], b = c == cl; scatter(ax, real(z(b)), imag(z(b)), 16, COL{cl}, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.3); end
        % view: animals + RFs, clipped to the bitmap
        ap = [pb; z]; xr = [min(real(ap)) max(real(ap))]; yr = [min(imag(ap)) max(imag(ap))]; w = max(diff(xr), diff(yr)) / 2 * 1.08;
        xl = mean(xr) + [-w w]; yl = mean(yr) + [-w w];
        if ~isempty(I), xl = min(max(xl, -size(I, 2) / 2), size(I, 2) / 2); yl = min(max(yl, -size(I, 1) / 2), size(I, 1) / 2); end
        axis(ax, 'equal'); xlim(ax, xl); ylim(ax, yl); set(ax, 'XTick', [], 'YTick', []); box(ax, 'on');
        plot(ax, xl(2) - 0.06 * diff(xl) - [2 * ppd 0], (yl(1) + 0.06 * diff(yl)) * [1 1], 'w-', 'LineWidth', 1.8);
        text(ax, xl(2) - 0.06 * diff(xl) - ppd, yl(1) + 0.06 * diff(yl), ['2' char(176)], 'Color', 'w', 'FontSize', 7, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        n_ = accumarray(c + 1, 1, [6 1]);
        title(ax, {sprintf('%s picture %d%s', ds, pic, bkname(ds, bk)), sprintf('on T %d | between %d | on D %d | outer T %d | outer D %d | not used %d', n_(3), n_(4), n_(5), n_(2), n_(6), n_(1))}, ...
            'FontSize', 6.5, 'FontWeight', 'normal', 'Interpreter', 'none');
        if e == 1, text(ax, -0.04, 0.5, BGL{k}, 'Units', 'normalized', 'Rotation', 90, 'HorizontalAlignment', 'center', 'FontSize', 9); end
    end
end
% legend
ax = axes(fig, 'Units', 'centimeters', 'Position', [0.6 0.2 29 1.0], 'Visible', 'off'); hold(ax, 'on'); xlim(ax, [0 1]); ylim(ax, [0 1]);
xs = 0.0;
for cl = [2 3 4 1 5]
    scatter(ax, xs + 0.005, 0.75, 30, COL{cl}, 'filled', 'MarkerEdgeColor', 'k'); text(ax, xs + 0.013, 0.75, LBL{cl}, 'FontSize', 7.5); xs = xs + 0.1;
end
scatter(ax, xs + 0.005, 0.75, 26, 'w', 'filled', 'MarkerEdgeColor', 'k'); text(ax, xs + 0.013, 0.75, 'not used', 'FontSize', 7.5);
text(ax, 0, 0.05, ['Nilson V1 RF centres (circle = RF radius). Green outline = T (crocodile), purple = D (monkey), dotted white = joint convex hull. ' ...
    'Per row: most outer-side RFs, most between RFs, then the two pictures with the most mixed labels. Counts = V1 sites per class.'], 'FontSize', 7);
exportgraphics(fig, fullfile(OUTD, 'ag_examples_N_V1.png'), 'Resolution', 220);
exportgraphics(fig, fullfile(OUTD, 'ag_examples_N_V1.pdf'), 'ContentType', 'vector');
close(fig); fprintf('done\n');

%% ===================================================================
function v = sort2(c)
% size of the second-largest class (mixed pictures score high)
n = sort(accumarray(c + 1, 1, [6 1]), 'descend'); v = n(2);
end

function s = bkname(ds, bk)
s = ''; if strcmp(ds, 'comp_back100'), if bk == 2, s = ' (city)'; else, s = ' (jungle)'; end, end
end

function [I, pC, pM] = loadpic(M, ds, pic, bk, Dk, CACHE, OUT)
R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'trialStim'); st = R.stim;
key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
i2 = find(st.fg == 2); i1 = find(st.fg == 1);
[f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
g1 = pairs(pic, 1); cP = st.cls(g1); cS = 3 - cP;
pP = st.aP(g1) * Dk.TPL(cP).w(:) + st.bP(g1);
if st.refl(g1), pS = st.aS(g1) * conj(Dk.TPL(cS).w(:)) + st.bS(g1); else, pS = st.aS(g1) * Dk.TPL(cS).w(:) + st.bS(g1); end
if cP == 1, pC = pP; pM = pS; gi = pairs(pic, 1); else, pC = pS; pM = pP; gi = pairs(pic, 2); end
I = [];
B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];
Cv = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, ds)), 'T'); keepT = true(height(Cv.T), 1);
if strcmp(ds, 'comp_back100'), K_ = load(fullfile(CACHE, sprintf('bk_%s_%s.mat', M, ds)), 'AL8'); keepT = K_.AL8(Cv.T.trial) == bk; end
zz = Cv.T.z(R.trialStim == gi & keepT);
if ~isempty(zz)
    f = sprintf('%s_stims%smonkey%s%s%s%s%03d.bmp', B, filesep, M, filesep, ds, filesep, mode(zz));
    if isfile(f), I = imread(f); if size(I, 3) == 1, I = repmat(I, 1, 1, 3); end, end
end
end
