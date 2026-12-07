%% gB_simple.m
% Simple overview figures for pooling group B (same crocodile + monkey,
% different placement in the visual field): example images, V1 RF coverage
% on the objects per dataset, late attentional modulation per dataset, and
% the same for the pooled data. Monkeys N and F, V1 only.
%   Coverage: every V1 site (SNR >= 2) x every stimulus layout, its true RF
%     centre (rf_frame_check.m) drawn in the crocodile's and the monkey's
%     own template frame. Grey = how many RF centres land there.
%   Modulation: from gB_<M>.mat (gA_attention.m, GROUP 'B'): for RF centres
%     on one object whose RF does not reach the other object,
%     response(that object attended) - response(other object attended),
%     same layout and site, mean 200-500 ms, kernel-averaged on the object.
% Output: results/dataset_pooling/gB_simple/*.png

OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
FIG = fullfile(OUT, 'gB_simple'); if ~isfolder(FIG), mkdir(FIG); end
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
cm = load([B '_code' filesep 'cmap_3d.mat']);
SETS = {'nat_9pos4', 'back_grid4', 'back_grid_half_NEW1'};
NAMES = {'9 positions (grey)', 'Growth-cone grid (city)', 'Screen grid (city)'};
DSIDX = [1 3 4];                          % index of each set in gA_attention's group-B list
TRUEK = containers.Map(SETS, {0.85, 0.85, 0.85 * 25.62 / 22.85});
TRUESY = struct('N', 1, 'F', -1);
OBJ = {'Crocodile', 'Monkey'};
SNR_TH = 2; BIN = 8; KERNEL = 15; MIN_W = 8; CLIM = 0.12;
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');

%% 1. example images (monkey F stimuli; nat_grid from monkey N)
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 20 5.6], 'Visible', 'off');
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
EX = {'F', 'nat_9pos4', '9pos_nat'; 'F', 'back_grid4', 'back_grid'; 'F', 'back_grid_half_NEW1', 'back_grid_half_NEW'; 'N', '', 'nat_grid'};
TT = {'9 positions, grey background', 'Growth-cone grid, city scene', 'Screen grid, city scene', 'Growth-cone grid, grey (N only, no MUA file)'};
for e = 1:3
    ax = nexttile(tl);
    if isempty(EX{e, 2})
        z = 1;
    else
        C = load(fullfile(OUT, sprintf('cov_%s_%s.mat', EX{e, 1}, EX{e, 2})), 'T');
        r = find(C.T.fg == 2 & (C.T.pos == 3 | ~strcmp(EX{e, 2}, 'nat_9pos4')), 1);
        z = C.T.z(r);
    end
    I = imread(sprintf('%s_stims%smonkey%s%s%s%s%03d.bmp', B, filesep, EX{e, 1}, filesep, EX{e, 3}, filesep, z));
    image(ax, I); axis(ax, 'image', 'off');
    title(ax, TT{e}, 'FontWeight', 'normal', 'FontSize', 8);
end
exportgraphics(fig, fullfile(FIG, 'b1_examples.png'), 'Resolution', 200); close(fig);

for M = 'NF'
    %% 2. RF coverage per dataset (true RF centres, every site x layout)
    PTS = cell(numel(SETS), 2); TPL = [];
    for k = 1:numel(SETS)
        C = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, SETS{k})), 'site', 'info');
        R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, SETS{k})), 'stim', 'SNR_day');
        TPL = C.info.TPL;
        site = C.site; raw = site.c / C.info.k;
        c = TRUEK(SETS{k}) * (real(raw) + 1i * TRUESY.(M) * imag(raw));
        c = c(R.SNR_day(site.ch) >= SNR_TH & isfinite(c)).';
        st = R.stim(R.stim.fg == 2, :);                       % one row per layout
        for g = 1:height(st)
            cP = st.cls(g); cS = 3 - cP;
            wP = (c - st.bP(g)) / st.aP(g);
            wS = (c - st.bS(g)) / st.aS(g); if st.refl(g), wS = conj(wS); end
            PTS{k, cP} = [PTS{k, cP}, wP]; PTS{k, cS} = [PTS{k, cS}, wS];
        end
    end
    E = frames(TPL, BIN);
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 17 3.6 * numel(SETS) + 1], 'Visible', 'off');
    tl = tiledlayout(fig, numel(SETS), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:numel(SETS)
        for cl = 1:2
            ax = nexttile(tl);
            f = draw_cov(ax, E(cl), TPL(cl), PTS{k, cl}, BIN);
            title(ax, sprintf('%s, %s: %.0f%% covered', NAMES{k}, lower(OBJ{cl}), 100 * f), ...
                'FontWeight', 'normal', 'FontSize', 7, 'Visible', 'on');
        end
    end
    exportgraphics(fig, fullfile(FIG, sprintf('b2_coverage_%s.png', M)), 'Resolution', 200); close(fig);

    %% 3. attentional modulation per dataset
    L = load(fullfile(OUT, 'gB', sprintf('gB_%s.mat', M)), 'O');
    O = L.O;
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 17 3.0 * numel(SETS) + 0.6], 'Visible', 'off');
    tl = tiledlayout(fig, numel(SETS), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    VAL = nan(numel(SETS) + 1, 2); NS = VAL;
    for k = 1:numel(SETS)
        for cl = 1:2
            ax = nexttile(tl);
            r = O.ds == DSIDX(k) & O.cls == cl;
            draw_mod(ax, E(cl), TPL(cl), O.w(r), O.m(r), KERNEL, MIN_W, cm.cmap_3d, CLIM);
            [VAL(k, cl), NS(k, cl)] = sitemean(O.ch(r), O.m(r));
            title(ax, sprintf('%s, %s: %+.3f', NAMES{k}, lower(OBJ{cl}), VAL(k, cl)), ...
                'FontWeight', 'normal', 'FontSize', 7, 'Visible', 'on');
        end
    end
    cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = 'attended - not attended (200-500 ms)';
    exportgraphics(fig, fullfile(FIG, sprintf('b3_modulation_%s.png', M)), 'Resolution', 200); close(fig);

    %% 4. pooled: coverage and modulation
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 17 7.4], 'Visible', 'off');
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for cl = 1:2
        ax = nexttile(tl, cl);
        f = draw_cov(ax, E(cl), TPL(cl), [PTS{:, cl}], BIN);
        title(ax, sprintf('Coverage, %s: %.0f%% covered', lower(OBJ{cl}), 100 * f), 'FontWeight', 'normal', ...
            'FontSize', 7, 'Visible', 'on');
    end
    for cl = 1:2
        ax = nexttile(tl, 2 + cl);
        r = O.cls == cl & ismember(O.ds, DSIDX);
        draw_mod(ax, E(cl), TPL(cl), O.w(r), O.m(r), KERNEL, MIN_W, cm.cmap_3d, CLIM);
        [VAL(end, cl), NS(end, cl)] = sitemean(O.ch(r), O.m(r));
        title(ax, sprintf('Modulation, %s: %+.3f', lower(OBJ{cl}), VAL(end, cl)), ...
            'FontWeight', 'normal', 'FontSize', 7, 'Visible', 'on');
    end
    cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = 'attended - not attended (200-500 ms)';
    exportgraphics(fig, fullfile(FIG, sprintf('b4_pooled_%s.png', M)), 'Resolution', 200); close(fig);
    fprintf('monkey %s: modulation (site means) per set [croc monkey]:\n', M); disp(round(VAL, 3)); disp(NS);
    save(fullfile(FIG, sprintf('values_%s.mat', M)), 'VAL', 'NS', 'SETS');
end

%% helpers
function E = frames(TPL, BIN)
for c = 1:2
    w = TPL(c).w;
    x0 = min(real(w)); x1 = max(real(w)); y0 = min(imag(w)); y1 = max(imag(w));
    mx = 0.45 * (x1 - x0); my = 0.6 * (y1 - y0);
    E(c).xe = (x0 - mx):BIN:(x1 + mx); E(c).ye = (y0 - my):BIN:(y1 + my); %#ok<AGROW>
end
end

function f = draw_cov(ax, E, T, w, BIN)
N = histcounts2(imag(w), real(w), E.ye, E.xe);
xc = E.xe(1:end - 1) + BIN / 2; yc = E.ye(1:end - 1) + BIN / 2;
[XX, YY] = meshgrid(xc, yc); in = inpolygon(XX, YY, real(T.w), imag(T.w));
f = mean(N(in) >= 3);
imagesc(ax, xc, yc, log10(N + 1)); hold(ax, 'on');
colormap(ax, flipud(gray(256)) * 0.85 + 0.15); clim(ax, [0 3]);
fill(ax, real(T.w), imag(T.w), [0.95 0.75 0.20], 'FaceAlpha', 0.18, 'EdgeColor', [0.85 0.45 0.05], 'LineWidth', 1);
set(ax, 'YDir', 'normal', 'DataAspectRatio', [1 1 1], 'Visible', 'off', 'XLim', E.xe([1 end]), 'YLim', E.ye([1 end]));
end

function draw_mod(ax, E, T, w, v, sd, minW, cmap, clim_)
pix = 2;
xv = E.xe(1):pix:E.xe(end); yv = E.ye(1):pix:E.ye(end);
[XX, YY] = meshgrid(xv, yv);
mask = inpolygon(XX, YY, real(T.w), imag(T.w));
ci = round((real(w) - xv(1)) / pix) + 1; ri = round((imag(w) - yv(1)) / pix) + 1;
ok = ci >= 1 & ci <= numel(xv) & ri >= 1 & ri <= numel(yv) & isfinite(v);
A = accumarray([ri(ok) ci(ok)], v(ok), size(XX)); Nn = accumarray([ri(ok) ci(ok)], 1, size(XX));
h = ceil(3 * sd / pix); k = exp(-0.5 * ((-h:h) * pix / sd) .^ 2);
bl = @(X) conv2(conv2(X, k, 'same'), k', 'same');
Wt = bl(Nn); Mp = bl(A) ./ max(Wt, eps);
rgb = ind2rgb(round(rescale(Mp, 1, size(cmap, 1), 'InputMin', -clim_, 'InputMax', clim_)), cmap);
alpha = min(1, Wt / minW) .* mask;
fill(ax, real(T.w), imag(T.w), [0.93 0.93 0.93], 'EdgeColor', 'none'); hold(ax, 'on');
image(ax, xv, yv, rgb, 'AlphaData', alpha);
plot(ax, real(T.w([1:end 1])), imag(T.w([1:end 1])), 'Color', [.25 .25 .25], 'LineWidth', 0.6);
bx = [min(real(T.w)) max(real(T.w))]; by = [min(imag(T.w)) max(imag(T.w))];
set(ax, 'YDir', 'normal', 'DataAspectRatio', [1 1 1], 'Visible', 'off', 'XLim', bx + [-1 1] * 0.04 * diff(bx), 'YLim', by + [-1 1] * 0.08 * diff(by));
colormap(ax, cmap); clim(ax, [-clim_ clim_]);
end

function [m, n] = sitemean(ch, v)
if isempty(v), m = NaN; n = 0; return; end
[~, ~, s] = unique(ch); sv = accumarray(s, v, [], @mean);
m = mean(sv); n = numel(sv);
end
