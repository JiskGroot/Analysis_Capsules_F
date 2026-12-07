%% lines_dist_profile.m
% Close vs far distractor test on the N lines_dist set (Feb 2022, grey
% background): two PARALLEL, non-touching capsules, centre-to-centre
% separation 150 / 225 / 300 px (design: fat_lines_coords_controls_parallel.m,
% control 'dist'). Per targeted array x separation x cue direction the same
% picture is shown with either capsule as target (fg 2: capsule through the
% array's design RF; fg 1: the parallel one) and two colour assignments.
%
% Observation = site x layout (array x separation x direction), colours averaged:
%   v = late(capsule A target) - late(capsule B target)   (A = array capsule)
% Target-centred coordinate across the capsules (both roles used; the second
% is the mirror y -> sep - y, v -> -v):
%   y = 0 target axis, y = sep distractor axis, |y| <= w/2 on the target, etc.
% Only RFs whose centre projects onto the capsules' length (between the end
% caps) enter the cross-section profile.
%
% RFs: V1 from the 2022 RF files (cov_build: selection files + ObjAtt_RFs
% channels), scaled by K (true frame; checked here against the 40-100 ms
% response vs capsule coverage), V4/IT from THINGS maps fitted to those V1
% positions. Sites: lines SNR >= 0.7 (normMUA_dist SNR). px/deg 25.86 (log).
%
% Output: results/dataset_pooling/gap/lines_dist/
%   lines_dist_cache_N.mat (10-ms bins), ld_frame_check.png, ld_examples.png,
%   ld_profile.png/.pdf (profiles per separation with target/distractor bands,
%   gap vs open side, models), ld_timecourse.png, ld_log.txt, ld_obs.mat
%
% Inputs (workspace, optional): K (true-frame scale; default from frame check), NBOOT

if ~exist('NBOOT', 'var'), NBOOT = 1000; end
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
FIG = fullfile(ROOT, 'results', 'dataset_pooling', 'gap', 'lines_dist'); if ~isfolder(FIG), mkdir(FIG); end
PPD = 25.86; SNR_TH = 0.7; HX = 512; HY = 384;
CHR = {1:512, 513:768, 769:1024}; AREAS = {'V1', 'V4', 'IT'};
TW = struct('base', [-100 0], 'early', [40 100], 'late', [200 500]);
[gx, gy] = meshgrid(linspace(-1, 1, 9)); in_ = gx .^ 2 + gy .^ 2 <= 1; DISC = gx(in_) + 1i * gy(in_);
CS = [0.62 0.80 0.62; 0.30 0.62 0.40; 0.08 0.36 0.20];      % separation 1-3 (close -> far)
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62]; CO = [0.45 0.45 0.45];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
diary(fullfile(FIG, 'ld_log.txt')); diary on
fprintf('\n==== lines_dist_profile %s ====\n', datestr(now));
rng(1);

%% ---------------- data (cached 10-ms bins) ----------------
fc = fullfile(FIG, 'lines_dist_cache_N.mat');
if isfile(fc)
    load(fc, 'TC', 'binc', 'AM', 'SNR');
else
    m = matfile([B 'monkeyN' filesep 'ObjAtt_lines_normMUA_dist.mat']); m2 = matfile([B 'monkeyN' filesep 'ObjAtt_lines_MUA_trials_dist.mat']);
    tb = m2.tb; AM = m2.ALLMAT; SNR = m.SNR;
    edges = -100:10:500; binc = edges(1:end - 1) + 5; nb = numel(binc);
    TC = zeros(1024, size(AM, 1), nb, 'single');
    for b = 1:nb
        idx = find(tb >= edges(b) & tb < edges(b + 1));
        TC(:, :, b) = single(mean(m.normMUA(:, :, idx(1):idx(end)), 3));
        if mod(b, 10) == 0, fprintf('  bins %d/%d\n', b, nb); end
    end
    save(fc, 'TC', 'binc', 'AM', 'SNR', '-v7.3');
end
win = @(w) mean(TC(:, :, binc > w(1) & binc < w(2)), 3);
Wl = double(win(TW.late)); We = double(win(TW.early)); Wb = double(win(TW.base));
ok = AM(:, 9) == 1;
fprintf('trials %d (correct %d); separations %s; arrays %s\n', size(AM, 1), sum(ok), mat2str(unique(AM(:, 3))'), mat2str(unique(AM(:, 2))'));

%% ---------------- geometry ----------------
LG = load([B 'monkeyN' filesep '_logs' filesep 'ObjAtt_lines_monkeyN_dist_20220210_B1.mat'], 'ALLCOORDS');
nSt = 216; G = struct('sF', [], 'tF', [], 'sB', [], 'tB', []);
for z = 1:nSt
    c = LG.ALLCOORDS.(sprintf('stim_%d', z));
    G.sF(z, 1) = c.s_fig(1) + 1i * c.s_fig(2); G.tF(z, 1) = c.t_fig(1) + 1i * c.t_fig(2);
    G.sB(z, 1) = c.s_back(1) + 1i * c.s_back(2); G.tB(z, 1) = c.t_back(1) + 1i * c.t_back(2);
end
% stimulus attributes from ALLMAT (col1 stim, 2 array, 3 separation, 4 fg, 5 dir, 6 angle, 7 width px, 8 colour)
ST = nan(nSt, 8); [u, iu] = unique(AM(:, 1)); ST(u, :) = AM(iu, 1:8);
% layouts: array x separation x direction (angle fixed within)
[lay, la, ls, ld] = findgroups(ST(:, 2), ST(:, 3), ST(:, 5)); nL = max(lay);
LAYT = table((1:nL)', la, ls, ld, nan(nL, 1), nan(nL, 1), complex(nan(nL, 1)), complex(nan(nL, 1)), complex(nan(nL, 1)), complex(nan(nL, 1)), ...
    'VariableNames', {'lay', 'array', 'sepLev', 'dir', 'w', 'sep', 'sA', 'tA', 'sBl', 'tBl'});
for L = 1:nL
    z2 = find(lay == L & ST(:, 4) == 2, 1);          % fg 2: target = array capsule A
    LAYT.sA(L) = G.sF(z2); LAYT.tA(L) = G.tF(z2); LAYT.sBl(L) = G.sB(z2); LAYT.tBl(L) = G.tB(z2);
    LAYT.w(L) = ST(z2, 7);
    uA = (G.tF(z2) - G.sF(z2)) / abs(G.tF(z2) - G.sF(z2));
    LAYT.sep(L) = abs(imag((G.sB(z2) - G.sF(z2)) / uA));
end
fprintf('%d layouts; separations (px) by level: ', nL);
for s = 1:3, fprintf('%d: %s  ', s, mat2str(unique(round(LAYT.sep(LAYT.sepLev == s)))')); end
fprintf('\ncapsule width (px) %s; length (px) %.0f-%.0f\n', mat2str(unique(round(LAYT.w))'), min(abs(LAYT.tA - LAYT.sA)), max(abs(LAYT.tA - LAYT.sA)));

%% ---------------- RFs ----------------
[c1, r1, ch1] = rf2022(B);
% frame check: per V1 site, 40-100 ms response per stimulus vs fraction of RF disc on either capsule
okS = SNR(ch1) >= SNR_TH; ks = 0.55:0.05:1.15; rk = nan(numel(ks), 2);
Es = zeros(numel(ch1), nSt); cntS = accumarray(AM(ok, 1), 1, [nSt 1]);
for z = 1:nSt, t = ok & AM(:, 1) == z; if any(t), Es(:, z) = mean(We(ch1, t) - Wb(ch1, t), 2); end, end
hasS = cntS > 0;
for fy = 1:2
    for ki = 1:numel(ks)
        sy = 3 - 2 * fy;                                  % +1 as stored (y up), -1 flipped
        cc = ks(ki) * (real(c1) + 1i * sy * imag(c1)); rr = ks(ki) * r1;
        P = cc + rr .* DISC.';
        cov = zeros(numel(ch1), nSt);
        for z = find(hasS)'
            cov(:, z) = mean(seg_dist(P, G.sF(z), G.tF(z)) <= ST(z, 7) / 2 | seg_dist(P, G.sB(z), G.tB(z)) <= ST(z, 7) / 2, 2);
        end
        r_ = nan(numel(ch1), 1);
        for i = find(okS)'
            x = cov(i, hasS)'; y = Es(i, hasS)';
            if std(x) > 0, r_(i) = corr(x, y); end
        end
        rk(ki, fy) = mean(r_, 'omitnan');
    end
end
[~, bi] = max(rk(:, 1)); kBest = ks(bi);
fprintf('frame check (V1, %d sites): mean r(coverage, 40-100 ms) y-up: %s\n   flipped: %s\n   best k %.2f (r %.3f); 2022 shapes estimate 0.75\n', ...
    sum(okS), mat2str(rk(:, 1)', 3), mat2str(rk(:, 2)', 3), kBest, rk(bi, 1));
if ~exist('K', 'var'), K = kBest; end
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 9 6.5], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');
plot(ax, ks, rk(:, 1), 'ko-', 'MarkerFaceColor', 'k', 'MarkerSize', 3); plot(ax, ks, rk(:, 2), 'o--', 'Color', [0.6 0.6 0.6], 'MarkerSize', 3);
xline(ax, K, 'r-'); xlabel(ax, 'RF-file scale k'); ylabel(ax, 'mean r (coverage vs 40-100 ms)'); legend(ax, {'y up', 'y flipped'}, 'Box', 'off', 'Location', 'best');
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7); title(ax, sprintf('V1 RF frame for lines\\_dist: k = %.2f', K), 'FontSize', 8, 'FontWeight', 'normal');
exportgraphics(fig, fullfile(FIG, 'ld_frame_check.png'), 'Resolution', 200); close(fig);
site = table(ch1, ones(numel(ch1), 1), K * c1, K * r1, 'VariableNames', {'ch', 'area', 'c', 'r'});
T = load(fullfile(ROOT, 'data', 'data_mat_thick', 'THINGS_RF1s_N.mat'));
cth = double(T.all_centrex(:)) + 1i * double(T.all_centrey(:)); sth = (double(T.all_szx(:)) + double(T.all_szy(:))) / 2;
valid = isfinite(cth) & abs(cth) < 1000 & isfinite(sth) & sth > 0;
fitOk = valid(site.ch) & SNR(site.ch) >= 1;
x = cth(site.ch(fitOk)); y = site.c(fitOk); A_ = [x ones(numel(x), 1)]; p = A_ \ y; wk = true(numel(x), 1);
for it = 1:5, res = abs(A_ * p - y); wk = res <= 2.5 * median(res); p = A_(wk, :) \ y(wk); end
fprintf('THINGS -> V1 fit: n %d (%d kept), scale %.3f, rot %.1f deg, median residual %.1f px\n', numel(x), sum(wk), abs(p(1)), angle(p(1)) * 180 / pi, median(abs(A_(wk, :) * p - y(wk))));
for a = 2:3
    ch = CHR{a}(:); ch = ch(valid(ch));
    site = [site; table(ch, a * ones(numel(ch), 1), p(1) * cth(ch) + p(2), abs(p(1)) * sth(ch) / 2, 'VariableNames', {'ch', 'area', 'c', 'r'})]; %#ok<AGROW>
end
site = site(SNR(site.ch) >= SNR_TH, :);
for a = 1:3, fprintf('%s: %d sites (SNR >= %.1f), median RF radius %.2f deg\n', AREAS{a}, sum(site.area == a), SNR_TH, median(site.r(site.area == a)) / PPD); end

%% ---------------- observations ----------------
% per stimulus means over correct trials, then fg2 - fg1 per layout, colours averaged
Ls = nan(1024, nSt); Es2 = nan(1024, nSt); Tz = nan(1024, nSt, numel(binc), 'single');
for z = 1:nSt
    t = ok & AM(:, 1) == z;
    if any(t), Ls(:, z) = mean(Wl(:, t), 2); Es2(:, z) = mean(We(:, t), 2); Tz(:, z, :) = mean(TC(:, t, :), 2); end
end
O = cell(nL, 1); TCO = cell(nL, 1);
for L = 1:nL
    z2 = find(lay == L & ST(:, 4) == 2); z1 = find(lay == L & ST(:, 4) == 1);
    if isempty(z2) || isempty(z1), continue; end
    ch = site.ch;
    v = mean(Ls(ch, z2), 2, 'omitnan') - mean(Ls(ch, z1), 2, 'omitnan');
    vE = mean(Es2(ch, z2), 2, 'omitnan') - mean(Es2(ch, z1), 2, 'omitnan');
    tc = mean(Tz(ch, z2, :), 2, 'omitnan') - mean(Tz(ch, z1, :), 2, 'omitnan');
    sA = LAYT.sA(L); tA = LAYT.tA(L); len = abs(tA - sA); uA = (tA - sA) / len;
    nrm = 1i * uA; if imag((LAYT.sBl(L) - sA) / uA) < 0, nrm = -nrm; end      % normal pointing from A to B
    rel = site.c - sA; xa = real(rel / uA); ya = real(rel ./ nrm);           % along, across (px)
    P = site.c + site.r .* DISC.'; w = LAYT.w(L);
    fA = mean(seg_dist(P, sA, tA) <= w / 2, 2); fB = mean(seg_dist(P, LAYT.sBl(L), LAYT.tBl(L)) <= w / 2, 2);
    n = numel(ch);
    O{L} = table(site.ch, site.area, L * ones(n, 1), LAYT.sepLev(L) * ones(n, 1), LAYT.sep(L) / PPD * ones(n, 1), w / PPD * ones(n, 1), ...
        xa / len, ya / PPD, site.r / PPD, fA, fB, v, vE, 'VariableNames', {'ch', 'area', 'lay', 'sepLev', 'sep', 'w', 'along', 'y', 'rDeg', 'fA', 'fB', 'v', 'vE'});
    TCO{L} = squeeze(tc);
end
O = vertcat(O{:}); TCO = vertcat(TCO{:});
good = isfinite(O.v); O = O(good, :); TCO = TCO(good, :);
inL = O.along >= 0 & O.along <= 1;
fprintf('observations %d (%d beside the capsules)\n', height(O), sum(inL));
% target-centred, both roles: role A (as measured) and role B (mirror)
D2 = [O(inL, :); O(inL, :)]; TC2 = [TCO(inL, :); -TCO(inL, :)];
nI = sum(inL); rb = (nI + 1):(2 * nI);
D2.y(rb) = D2.sep(rb) - D2.y(rb); D2.v(rb) = -D2.v(rb); D2.vE(rb) = -D2.vE(rb);
tmp = D2.fA(rb); D2.fA(rb) = D2.fB(rb); D2.fB(rb) = tmp; D2.role = [ones(nI, 1); 2 * ones(nI, 1)];
D2.fT = D2.fA; D2.fD = D2.fB;
D2.rgn = zeros(height(D2), 1);
D2.rgn(abs(D2.y) <= D2.w / 2) = 1;                                       % on target
D2.rgn(abs(D2.y - D2.sep) <= D2.w / 2) = 2;                              % on distractor
D2.rgn(D2.y > D2.w / 2 & D2.y < D2.sep - D2.w / 2) = 3;                  % gap
D2.rgn(D2.y < -D2.w / 2) = 4;                                            % open side behind target
D2.rgn(D2.y > D2.sep + D2.w / 2) = 5;                                    % behind distractor
D2.dE = abs(D2.y) - D2.w / 2;                                            % distance from target edge (deg)
save(fullfile(FIG, 'ld_obs.mat'), 'O', 'D2', 'LAYT', 'site', 'K', 'PPD', 'binc', 'TC2');

%% ---------------- example stimuli ----------------
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 27 9.5], 'Color', 'w');
exA = mode(LAYT.array);
for s = 1:3
    L = find(LAYT.array == exA & LAYT.sepLev == s & LAYT.dir == 1, 1);
    ax = axes(fig, 'Units', 'centimeters', 'Position', [0.6 + (s - 1) * 8.9 0.6 8.4 7.6]); hold(ax, 'on');
    patch(ax, [-HX HX HX -HX], [-HY -HY HY HY], [0.5 0.5 0.5], 'EdgeColor', 'none');
    draw_caps(ax, LAYT.sA(L), LAYT.tA(L), LAYT.w(L), CT);
    draw_caps(ax, LAYT.sBl(L), LAYT.tBl(L), LAYT.w(L), CD);
    plot(ax, real(LAYT.sA(L)), imag(LAYT.sA(L)), 'o', 'MarkerSize', 4, 'MarkerFaceColor', [1 1 0.2], 'MarkerEdgeColor', 'k');
    q = O(O.lay == L, :); [~, ia] = ismember(q.ch, site.ch); cc = site.c(ia);
    for a = 1:2
        g = q.area == a & q.along >= 0 & q.along <= 1;
        rgnc = zeros(sum(g), 3) + 0.95; yy = q.y(g); ww = q.w(g); sp = q.sep(g);
        rgnc(abs(yy) <= ww / 2, :) = repmat(CT, sum(abs(yy) <= ww / 2), 1);
        rgnc(abs(yy - sp) <= ww / 2, :) = repmat(CD, sum(abs(yy - sp) <= ww / 2), 1);
        gg = yy > ww / 2 & yy < sp - ww / 2; rgnc(gg, :) = repmat([1 0.85 0.2], sum(gg), 1);
        mk = 'o'; if a == 2, mk = 's'; end
        scatter(ax, real(cc(g)), imag(cc(g)), 8, rgnc, mk, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.2);
        gO = q.area == a & ~(q.along >= 0 & q.along <= 1);
        scatter(ax, real(cc(gO)), imag(cc(gO)), 5, [0.3 0.3 0.3], mk);
    end
    plot(ax, 0, 0, 'r+', 'MarkerSize', 6);
    mid = (LAYT.sA(L) + LAYT.tA(L)) / 2; nrm = 1i * (LAYT.tA(L) - LAYT.sA(L)) / abs(LAYT.tA(L) - LAYT.sA(L));
    if imag((LAYT.sBl(L) - LAYT.sA(L)) / ((LAYT.tA(L) - LAYT.sA(L)))) < 0, nrm = -nrm; end
    plot(ax, real(mid + nrm * [-3 * PPD, LAYT.sep(L) + 3 * PPD]), imag(mid + nrm * [-3 * PPD, LAYT.sep(L) + 3 * PPD]), 'k:', 'LineWidth', 0.8);
    plot(ax, -HX + 30 + [0 2 * PPD], -HY + 30 * [1 1], 'w-', 'LineWidth', 2);
    axis(ax, 'equal'); xlim(ax, [-HX HX]); ylim(ax, [-HY HY]); axis(ax, 'off');
    title(ax, sprintf('separation %d: %.0f px = %.1f\\circ centre-to-centre, gap %.1f\\circ', s, LAYT.sep(L), LAYT.sep(L) / PPD, (LAYT.sep(L) - LAYT.w(L)) / PPD), ...
        'FontSize', 8, 'FontWeight', 'normal');
end
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [0.5 8.5 26 1], 'EdgeColor', 'none', 'FontSize', 7, 'String', ...
    sprintf(['lines\\_dist (monkey N), array %d layouts, full screen. Green = target capsule (array capsule, cue = yellow dot), purple = distractor; ' ...
    'RF centres (V1 circles, V4 squares; SNR >= 0.7, true frame k = %.2f): green on target, purple on distractor, yellow in the gap, white outside; ' ...
    'open grey = beyond the capsule ends (not used). Dotted = the cross-section axis; red + = fixation; white bar = 2 deg.'], exA, K));
exportgraphics(fig, fullfile(FIG, 'ld_examples.png'), 'Resolution', 200); close(fig);

%% ---------------- profiles ----------------
YE = -4:0.5:15; yc = YE(1:end - 1) + 0.25;
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 30 16], 'Color', 'w');
RES = struct();
for a = 1:2
    Da = D2(D2.area == a, :);
    % A: cross-section profile per separation, with object bands
    ax = axes(fig, 'Units', 'centimeters', 'Position', [2 8.6 - (a - 1) * 7.3 11 5.6]); hold(ax, 'on');
    yl = [-0.15 0.25]; if a == 2, yl = [-0.3 0.4]; end
    wm = median(Da.w);
    patch(ax, [-wm wm wm -wm] / 2, yl([1 1 2 2]), CT, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
    for s = 1:3
        q = Da(Da.sepLev == s, :); sp = median(q.sep);
        patch(ax, sp + [-wm wm wm -wm] / 2, yl(1) + [0 0 0.06 0.06] * diff(yl) + (s - 1) * 0.07 * diff(yl), CS(s, :), 'EdgeColor', 'none');
        [mu, lo, hi] = prof1(q.ch, q.v, q.y, YE, NBOOT);
        band(ax, yc, mu, lo, hi, CS(s, :), '-');
        xline(ax, sp, ':', 'Color', CS(s, :));
    end
    yline(ax, 0, 'Color', [0.78 0.78 0.78]); xline(ax, 0, 'Color', [0.78 0.78 0.78]); ylim(ax, yl); xlim(ax, [-4 15]); fmt(ax);
    ylabel(ax, sprintf('%s\nT - D modulation', AREAS{a}), 'FontSize', 8);
    if a == 2, xlabel(ax, 'position across the capsules (deg; 0 = target axis)', 'FontSize', 8); end
    if a == 1
        title(ax, 'Cross-section: target (green band) -> gap -> distractor (bars at bottom)', 'FontSize', 8, 'FontWeight', 'normal');
        for s = 1:3, text(ax, 0.99, 0.97 - 0.08 * (s - 1), sprintf('separation %.1f\\circ', median(Da.sep(Da.sepLev == s))), 'Units', 'normalized', ...
                'HorizontalAlignment', 'right', 'FontSize', 7, 'Color', CS(s, :)); end
    end
    % B: gap side vs open side vs distance from target edge
    ax = axes(fig, 'Units', 'centimeters', 'Position', [14.6 8.6 - (a - 1) * 7.3 6.2 5.6]); hold(ax, 'on');
    DE = 0:0.5:6; dc = DE(1:end - 1) + 0.25;
    q = Da(Da.rgn == 4, :); [mu, lo, hi] = prof1(q.ch, q.v, q.dE, DE, NBOOT); band(ax, dc, mu, lo, hi, CO, '-');
    for s = 1:3
        q = Da(Da.rgn == 3 & Da.sepLev == s, :); [mu, lo, hi] = prof1(q.ch, q.v, q.dE, DE, NBOOT); band(ax, dc, mu, lo, hi, CS(s, :), '-');
    end
    yline(ax, 0, 'Color', [0.78 0.78 0.78]); xlim(ax, [0 6]); fmt(ax);
    if a == 1, title(ax, 'Gap (per separation) vs open side', 'FontSize', 8, 'FontWeight', 'normal');
        text(ax, 0.98, 0.95, 'open side (behind target)', 'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontSize', 7, 'Color', CO); end
    if a == 2, xlabel(ax, 'distance from target edge (deg)', 'FontSize', 8); end
    % C: models on gap observations
    q = Da(Da.rgn == 3, :);
    q.G = q.sep - q.w; q.dT = q.y - q.w / 2; q.dD = q.sep - q.w / 2 - q.y;
    R = models_ld(q, NBOOT);
    % open vs gap at matched dT and dD is impossible here (dD differs by design); report dE-matched open - gap per separation
    g = Da(ismember(Da.rgn, [3 4]) & Da.dE < 2 & Da.role == 1, :);
    [e_, c_, R.og13] = og_sep(g, NBOOT); R.og = [e_' c_'];
    % gap side near the target (dE < 2) per separation
    for s = 1:3
        q2 = Da(Da.sepLev == s & Da.rgn == 3 & Da.dE < 2 & Da.role == 1, :);
        [mu, lo, hi] = prof1(q2.ch, q2.v, zeros(height(q2), 1), [-1 1], NBOOT); R.gapNear(s, :) = [mu lo hi];
        q2 = Da(Da.sepLev == s & Da.rgn == 4 & Da.dE < 2, :);
        [mu, lo, hi] = prof1(q2.ch, q2.v, zeros(height(q2), 1), [-1 1], NBOOT); R.openNear(s, :) = [mu lo hi];
    end
    RES.(AREAS{a}) = R;
    ax = axes(fig, 'Units', 'centimeters', 'Position', [22.8 8.6 - (a - 1) * 7.3 6.4 5.6]); hold(ax, 'on');
    CMOD = [0.7 0.7 0.7; 0.35 0.35 0.35; 0.18 0.55 0.34];
    for mi = 1:3, bar(ax, mi, 100 * R.r2(mi), 0.7, 'FaceColor', CMOD(mi, :), 'EdgeColor', 'none'); end
    set(ax, 'XTick', 1:3, 'XTickLabel', {'spill', 'fixed', 'scaled'}); xlim(ax, [0.4 3.6]); fmt(ax); ylabel(ax, 'CV R^2 (%)', 'FontSize', 8);
    text(ax, 0.02, 0.98, sprintf('scaled - fixed %+.2f%% [%+.2f %+.2f]\nL %.2f deg, k %.2f\nopen - gap (dE < 2): %+.3f / %+.3f / %+.3f\nclose - far: %+.3f [%+.3f %+.3f]', ...
        100 * R.d21, 100 * R.d21ci, R.L, R.k, R.og(:, 1), R.og13), 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 6);
    if a == 1, title(ax, 'Models (gap observations)', 'FontSize', 8, 'FontWeight', 'normal'); end
    fprintf('\n-- %s: %d obs beside capsules (%d sites)\n', AREAS{a}, height(Da) / 2, numel(unique(Da.ch)));
    for r_ = 1:5, fprintf('   region %d: n %d, mean v %+.3f\n', r_, sum(Da.rgn == r_), mean(Da.v(Da.rgn == r_))); end
    for s = 1:3
        q2 = Da(Da.sepLev == s & Da.rgn == 3, :);
        fprintf('   sep %d (%.1f deg): gap n %d | dE<2: gap side %+.3f [%+.3f %+.3f], open side %+.3f [%+.3f %+.3f], open-gap %+.3f [%+.3f %+.3f]\n', ...
            s, median(Da.sep(Da.sepLev == s)), height(q2), R.gapNear(s, :), R.openNear(s, :), R.og(s, :));
    end
    fprintf('   close vs far: (open-gap) sep1 - sep3 = %+.3f [%+.3f %+.3f]\n', R.og13);
    fprintf('   CV R2 x100: spill %.2f fixed %.2f scaled %.2f; scaled - fixed %+.2f [%+.2f %+.2f]; L %.2f deg, k %.2f\n', 100 * R.r2, 100 * R.d21, 100 * R.d21ci, R.L, R.k);
end
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [1 14.6 28 1.2], 'EdgeColor', 'none', 'FontSize', 7, 'String', ...
    sprintf(['lines\\_dist, monkey N, late 200-500 ms, swap measure (target attended - distractor attended), mean over sites with 95%% CI (site bootstrap). ' ...
    'Every observation enters twice (as measured and as its mirror with the roles swapped), so curves are antisymmetric about the midpoint by construction. ' ...
    'Green band = target capsule; coloured bars at the bottom = distractor capsule for each separation. RFs beside the capsules only; true-frame k = %.2f; %.2f px/deg.'], K, PPD));
exportgraphics(fig, fullfile(FIG, 'ld_profile.png'), 'Resolution', 200);
exportgraphics(fig, fullfile(FIG, 'ld_profile.pdf'), 'ContentType', 'vector'); close(fig);

%% ---------------- time course per region ----------------
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 20 7], 'Color', 'w');
RC = {CT, [0.85 0.65 0.1], [0.95 0.85 0.4], CO, CD}; RL = {'target', 'gap, < 1.5\circ from target', 'gap, > 1.5\circ', 'open side', 'distractor'};
for a = 1:2
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.6 + (a - 1) * 9.6 1.2 8.2 4.8]); hold(ax, 'on');
    for r_ = 1:5
        switch r_
            case 1, g = D2.rgn == 1;
            case 2, g = D2.rgn == 3 & D2.dE < 1.5;
            case 3, g = D2.rgn == 3 & D2.dE >= 1.5;
            case 4, g = D2.rgn == 4 & D2.dE < 3;
            case 5, g = D2.rgn == 2;
        end
        g = g & D2.area == a;
        if nnz(g) < 20, continue; end
        [~, ~, sid] = unique(D2.ch(g)); X = double(TC2(g, :));
        sm = splitapply(@(x) mean(x, 1), X, sid);
        plot(ax, binc, mean(sm, 1), '-', 'Color', RC{r_}, 'LineWidth', 1.5);
    end
    yline(ax, 0, 'Color', [0.78 0.78 0.78]); xline(ax, 0, 'Color', [0.78 0.78 0.78]); xlim(ax, [-100 500]); fmt(ax);
    xlabel(ax, 'time from stimulus onset (ms)', 'FontSize', 8); title(ax, AREAS{a}, 'FontSize', 8, 'FontWeight', 'normal');
    if a == 1, ylabel(ax, 'T - D modulation', 'FontSize', 8);
        for r_ = 1:5, text(ax, 0.02, 0.98 - 0.08 * (r_ - 1), RL{r_}, 'Units', 'normalized', 'Color', RC{r_}, 'FontSize', 6, 'VerticalAlignment', 'top'); end
    end
end
exportgraphics(fig, fullfile(FIG, 'ld_timecourse.png'), 'Resolution', 200); close(fig);
save(fullfile(FIG, 'ld_obs.mat'), 'RES', '-append');
diary off

%% ===================================================================
function [c, r, ch] = rf2022(B)
% V1 RF centres / radii (px, y up, design frame) of N 2022 RF files with channel numbers (as cov_build)
D = [B '_stims' filesep 'monkeyN' filesep 'RFs' filesep];
CH = load([B 'monkeyN' filesep 'ObjAtt_RFs.mat']);
c = []; r = []; ch = [];
for a = 1:8
    f = sprintf('%sarray%d_good_rfs_selection.mat', D, a);
    if a == 5, f = [B '_stims' filesep 'monkeyN' filesep 'comp_back25' filesep 'array5_good_rfs_selection.mat']; end
    if a == 3 || ~isfile(f), f = sprintf('%sarray%d_good_rfs.mat', D, a); end
    if ~isfile(f), continue; end
    R = load(f);
    if isfield(R, 'fin_goods'), g = logical(R.fin_goods(:)); else, g = true(numel(R.centrex), 1); end
    if a > numel(CH.array_chns) || numel(CH.array_chns{a}) ~= sum(g), continue; end
    cx = R.centrex(:); cy = R.centrey(:); rr = mean([R.szx(:) R.szy(:)], 2) / 2;
    c = [c; cx(g) + 1i * cy(g)]; r = [r; rr(g)]; ch = [ch; CH.array_chns{a}(:)]; %#ok<AGROW>
end
end

function d = seg_dist(P, a, b)
ab = b - a; t = real((P - a) .* conj(ab)) / abs(ab) ^ 2; t = min(max(t, 0), 1);
d = abs(P - (a + t * ab));
end

function draw_caps(ax, a, b, w, col)
u = (b - a) / abs(b - a); n = 1i * u; th = linspace(-pi / 2, pi / 2, 30);
arc1 = b + (w / 2) * u .* exp(1i * th); arc2 = a - (w / 2) * u .* exp(1i * th);
p = [arc1, arc2];
patch(ax, real(p), imag(p), col, 'EdgeColor', 'none');
end

function R = models_ld(q, NB)
% fixed reach (deg) vs reach scaled by the gap, spill covariate; site-weighted, leave-sites-out CV
[uk, ~, sid] = unique(q.ch); ns = numel(uk);
w = 1 ./ accumarray(sid, 1); w = w(sid);
X0 = q.fT - q.fD; v = q.v; dT = max(q.dT, 0); dD = max(q.dD, 0); G = q.G;
LG = exp(linspace(log(0.1), log(30), 36)); KG = exp(linspace(log(0.02), log(2), 30));
S1 = @(L) exp(-dT / L) - exp(-dD / L); S2 = @(kk) exp(-dT ./ (kk * G)) - exp(-dD ./ (kk * G));
fold = mod(randperm(ns)', 10) + 1; fold = fold(sid);
pred = zeros(numel(v), 3);
for f = 1:10
    tr = fold ~= f; te = ~tr;
    p0 = wlsp(X0(tr), v(tr), w(tr)); pred(te, 1) = X0(te) * p0;
    L = gridb(@(L) [X0 S1(L)], LG, v, w, tr); X1 = [X0 S1(L)]; p = wlsp(X1(tr, :), v(tr), w(tr)); pred(te, 2) = X1(te, :) * p;
    kk = gridb(@(kk) [X0 S2(kk)], KG, v, w, tr); X2 = [X0 S2(kk)]; p = wlsp(X2(tr, :), v(tr), w(tr)); pred(te, 3) = X2(te, :) * p;
end
e2 = (v - pred) .^ 2; den = sum(w .* v .^ 2);
R.r2 = 1 - sum(w .* e2) / den;
ds = accumarray(sid, w .* (e2(:, 2) - e2(:, 3))); dn = accumarray(sid, w .* v .^ 2);
R.d21 = sum(ds) / sum(dn); bs = zeros(NB, 1);
for i = 1:NB, b = randi(ns, ns, 1); bs(i) = sum(ds(b)) / sum(dn(b)); end
R.d21ci = prctile(bs, [2.5 97.5]);
all_ = true(numel(v), 1);
R.L = gridb(@(L) [X0 S1(L)], LG, v, w, all_); R.k = gridb(@(kk) [X0 S2(kk)], KG, v, w, all_);
end

function best = gridb(Xf, grid, v, w, tr)
sse = inf; best = NaN;
for g = grid
    X = Xf(g); p = wlsp(X(tr, :), v(tr), w(tr)); e = sum(w(tr) .* (v(tr) - X(tr, :) * p) .^ 2);
    if e < sse, sse = e; best = g; end
end
end

function p = wlsp(X, y, w)
sw = sqrt(w); p = (X .* sw) \ (y .* sw);
end

function d = og_est(g, bn, wt)
dd = nan(4, 1); nn = zeros(4, 1);
for b_ = 1:4
    o = bn == b_ & g.rgn == 4; q = bn == b_ & g.rgn == 3;
    if sum(wt(o)) > 0 && sum(wt(q)) > 0
        dd(b_) = sum(wt(o) .* g.v(o)) / sum(wt(o)) - sum(wt(q) .* g.v(q)) / sum(wt(q)); nn(b_) = sum(wt(o)) + sum(wt(q));
    end
end
k_ = isfinite(dd); d = sum(dd(k_) .* nn(k_)) / sum(nn(k_));
end

function [mu, lo, hi] = prof1(ch, v, x, E, NB)
nb = numel(E) - 1; mu = nan(1, nb); lo = mu; hi = mu;
[~, ~, b] = histcounts(x, E);
for i = 1:nb
    g = b == i; if nnz(g) < 15, continue; end
    [~, ~, sid] = unique(ch(g)); sm = accumarray(sid, v(g), [], @mean); ns = numel(sm);
    if ns < 4, continue; end
    mu(i) = mean(sm); bs = mean(sm(randi(ns, ns, NB)), 1); lo(i) = prctile(bs, 2.5); hi(i) = prctile(bs, 97.5);
end
end

function band(ax, x, mu, lo, hi, col, ls)
% contiguous runs only (no lines across unsampled bins)
ok = isfinite(mu) & isfinite(lo); if ~any(ok), return; end
d = diff([0 ok 0]); st = find(d == 1); en = find(d == -1) - 1;
for r = 1:numel(st)
    k = st(r):en(r);
    if numel(k) > 1, fill(ax, [x(k) fliplr(x(k))], [lo(k) fliplr(hi(k))], col, 'EdgeColor', 'none', 'FaceAlpha', 0.15); end
    plot(ax, x(k), mu(k), ls, 'Color', col, 'LineWidth', 1.5, 'Marker', '.', 'MarkerSize', 6);
end
end

function [est, ci, dci] = og_sep(g, NB)
% open - gap (dE < 2, 0.5-deg dE bins) per separation, paired site bootstrap; dci = sep1 - sep3 [est lo hi]
[uk, ~, sid] = unique(g.ch); ns = numel(uk);
[~, ~, bn] = histcounts(g.dE, 0:0.5:2);
f = @(wt) arrayfun(@(s) og_est(g(g.sepLev == s, :), bn(g.sepLev == s), wt(g.sepLev == s)), 1:3);
est = f(ones(height(g), 1)); bs = nan(NB, 3);
for i = 1:NB, c = accumarray(randi(ns, ns, 1), 1, [ns 1]); bs(i, :) = f(c(sid)); end
ci = prctile(bs, [2.5 97.5]); dd = bs(:, 1) - bs(:, 3);
dci = [est(1) - est(3), prctile(dd, [2.5 97.5])];
end

function fmt(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.5);
end
