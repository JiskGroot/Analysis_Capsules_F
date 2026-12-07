%% frame_check_fig.m
% Visual check of the RF frame (2026-12-03). Whole screen (1024 x 768 px, fixation = centre, +):
% the RFs are the same in every panel; only the stimulus changes. Each RF centre is coloured
% by that site's onset response (40-100 ms) to this stimulus, z-scored over all stimuli of the
% set: if the frame is right, RFs on an object are warm, RFs on the background are cold.
% Monkey N, V1 (sites of the gap analyses). Animals: RF positions as in animals_gap / nat_xsection.
% Lines: RF positions as in lines_gap.m (THINGS mapped by LFIT: screen = LFIT(1) * THINGS + LFIT(2)).
% Output: results/dataset_pooling/gap/frame_verify/frame_check_N.png

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
RES = [ROOT 'results\']; DM = [ROOT 'data\data_mat\'];
OUT = fullfile(RES, 'dataset_pooling'); CACHE = fullfile(OUT, 'sameobj', 'cache');
OUTD = fullfile(OUT, 'gap', 'frame_verify'); M = 'N'; if ~exist('AREA', 'var'), AREA = 1; end; ANM = {'V1', 'V4', 'IT'}; HX = 512; HY = 384; ppd = 25.86;
L_ = load(fullfile(OUT, 'gap', 'lines_gap', 'lg_obs.mat'), 'O', 'LFIT'); LG = L_.O;
if ~exist('LFIT', 'var'), LFIT = L_.LFIT.(M); end
XS = load(fullfile(OUT, 'gap', 'nat_xsection', 'xs_obs.mat'), 'X'); XS = XS.X;
B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
cmap = [linspace(0.15, 1, 64)' linspace(0.30, 1, 64)' linspace(0.75, 1, 64)'; linspace(1, 0.85, 64)' linspace(1, 0.15, 64)' linspace(1, 0.10, 64)'];
fig = figure('Units', 'centimeters', 'Position', [1 1 30 15.5], 'Color', 'w', 'Visible', 'off');
pan = 0;
% ---------------- animals: comp_nat (3 pictures) and comp_back100 (1 picture)
for ds = {'comp_nat', 'comp_back100'}
    ds = ds{1}; k = 1 + strcmp(ds, 'comp_back100');
    Dk = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = Dk.Dk; s = Dk.site; keep = find(s.snr >= -inf & ~s.noisy);
    u = unique(XS{k}.site(XS{k}.area == AREA)); z = s.c(keep(u)); r = s.r(keep(u)); ch = s.ch(keep(u));
    R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'trialStim', 'Wearly'); st = R.stim; ts = R.trialStim;
    We = double(R.Wearly); fh = fullfile(OUT, sprintf('resp_%s_%s_hi.mat', M, ds)); if isfile(fh), H = load(fh, 'Wearly'); We = [We; double(H.Wearly)]; end; E = We(ch, :); nSt = height(st); okS = find(accumarray(ts, 1, [nSt 1]) > 0);
    Es = nan(numel(ch), nSt); for j = okS', Es(:, j) = mean(E(:, ts == j), 2); end
    Zs = (Es - mean(Es(:, okS), 2, 'omitnan')) ./ std(Es(:, okS), 0, 2, 'omitnan');
    Cv = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, ds)), 'T');
    if strcmp(ds, 'comp_nat'), pick = okS(round(linspace(5, numel(okS) - 5, 3))); else, pick = okS(round(numel(okS) / 3)); end
    for j = pick'
        pan = pan + 1; ax = subplot(2, 3, pan); hold(ax, 'on');
        zz = Cv.T.z(ts == j); I = [];
        if ~isempty(zz)
            f = sprintf('%s_stims%smonkey%s%s%s%s%03d.bmp', B, filesep, M, filesep, ds, filesep, mode(zz));
            if isfile(f), I = imread(f); if size(I, 3) == 1, I = repmat(I, 1, 1, 3); end, end
        end
        if ~isempty(I), image(ax, 'XData', (1:size(I, 2)) - size(I, 2) / 2, 'YData', size(I, 1) / 2 - (1:size(I, 1)), 'CData', I); end
        [pP, pS] = polys(st, j, Dk.TPL);
        plot(ax, real([pP; pP(1)]), imag([pP; pP(1)]), 'w-', 'LineWidth', 0.6); plot(ax, real([pS; pS(1)]), imag([pS; pS(1)]), 'w-', 'LineWidth', 0.6);
        draw_rfs(ax, z, r, Zs(:, j), cmap);
        finish(ax, sprintf('%s stimulus %d (bitmap %s): %dx%d px', ds, j, num2str(mode(zz)), size(I, 2), size(I, 1)), ppd);
    end
end
% ---------------- lines: 2 stimuli
G_ = load([RES sprintf('Tall_IT_lines_%s.mat', M)]); AC = G_.ALLCOORDS; TAB = double(G_.RTAB384);
R = load([RES 'Resp_capsules_N_d12.mat']); R = R.R; tw = R.timeWindows; bE = tw(:, 1) >= 40 & tw(:, 2) <= 100;
TH = load([DM 'THINGS_RF1s_N.mat']);
ch = unique(LG.ch(LG.M == M & LG.area == AREA));
zt = double(TH.all_centrex(ch)') + 1i * double(TH.all_centrey(ch)'); rt = (double(TH.all_szx(ch)') + double(TH.all_szy(ch)')) / 4;
z = LFIT(1) * zt + LFIT(2); r = abs(LFIT(1)) * rt;
E = mean(R.meanAct(ch, :, bE), 3); Zs = (E - mean(E, 2)) ./ std(E, 0, 2);
for j = [38 200]
    pan = pan + 1; if pan > 6, break; end
    ax = subplot(2, 3, pan); hold(ax, 'on');
    fill(ax, [-HX HX HX -HX], [-HY -HY HY HY], [0.5 0.5 0.5], 'EdgeColor', 'none');
    c = AC.(sprintf('stim_%d', j)); sP = double(c.s(1)) + 1i * double(c.s(2));
    for e = {c.t_fig, c.t_back}
        p = capsule(sP, double(e{1}(1)) + 1i * double(e{1}(2)), TAB(j, 7)); fill(ax, real(p), imag(p), [0.2 0.2 0.2], 'EdgeColor', 'w', 'LineWidth', 0.5);
    end
    draw_rfs(ax, z, r, Zs(:, j), cmap);
    finish(ax, sprintf('lines stimulus %d (capsules from ALLCOORDS)', j), ppd);
end
colormap(fig, cmap); cb = colorbar(ax, 'Position', [0.93 0.3 0.012 0.4]); clim(ax, [-2 2]); cb.Label.String = 'onset response (z over stimuli)'; cb.FontSize = 7;
sgtitle(fig, {['Monkey N, ' ANM{AREA} ' RFs on the full screen (+ = fixation). RFs are the same in every panel; colour = onset response (40-100 ms) to this stimulus'], ...
    'Correct frame: RFs on an object are red, on the background blue. Circle = RF radius.'}, 'FontSize', 8);
exportgraphics(fig, fullfile(OUTD, sprintf('frame_check_%s_%s.png', M, ANM{AREA})), 'Resolution', 200); close(fig);

%% ===================================================================
function draw_rfs(ax, z, r, v, cmap)
th = exp(1i * linspace(0, 2 * pi, 30));
for i = 1:numel(z), plot(ax, real(z(i) + r(i) * th), imag(z(i) + r(i) * th), '-', 'Color', [1 1 1 0.25], 'LineWidth', 0.3); end
scatter(ax, real(z), imag(z), 9, v, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.2); colormap(ax, cmap); clim(ax, [-2 2]);
end

function finish(ax, ttl, ppd)
plot(ax, [-10 10], [0 0], 'y-', 'LineWidth', 1.2); plot(ax, [0 0], [-10 10], 'y-', 'LineWidth', 1.2);
plot(ax, 400 + [-5 * ppd 0], -350 * [1 1], 'w-', 'LineWidth', 2); text(ax, 400 - 2.5 * ppd, -340, ['5' char(176)], 'Color', 'w', 'FontSize', 7, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
axis(ax, 'equal'); xlim(ax, [-512 512]); ylim(ax, [-384 384]); set(ax, 'XTick', [], 'YTick', [], 'Box', 'on');
title(ax, ttl, 'FontSize', 7, 'FontWeight', 'normal', 'Interpreter', 'none');
end

function p = capsule(a, b, w)
u = (b - a) / abs(b - a); th = linspace(-pi / 2, pi / 2, 30);
p = [b + (w / 2) * u .* exp(1i * th), a - (w / 2) * u .* exp(1i * th)].';
end

function [pP, pS] = polys(st, gi, TPL)
cP = st.cls(gi); cS = 3 - cP;
pP = st.aP(gi) * TPL(cP).w(:) + st.bP(gi);
if st.refl(gi), pS = st.aS(gi) * conj(TPL(cS).w(:)) + st.bS(gi); else, pS = st.aS(gi) * TPL(cS).w(:) + st.bS(gi); end
end
