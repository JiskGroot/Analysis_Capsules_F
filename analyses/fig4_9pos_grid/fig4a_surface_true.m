%% fig4a_surface_true.m
% Monkey F, nat_9pos4: the Fig. 4a attention surface (attended - distractor
% along the 9 positions) with each stimulus labelled by where the targeted
% RF REALLY was, next to the same surface with the designed labels.
%
% Why: the F RF files store y down; the 2024 generator read y up, so the
% targeted RF of every stimulus sits at the vertical mirror image of the
% designed one (dataset_pooling/rf_frame_check.m).
%
% Position axis (make_randatab_shapes_nat_9pos.m): all 9 positions lie on
% one circle around the start cue s (radius |s - RF|, crocodile template
% frame). 3 = the targeted RF (crocodile centre), 2/4 = where the circle
% crosses the crocodile outline, 6/8 = where it crosses the monkey, 4 and 6
% the facing pair, 5 = middle of the gap, 7 = middle of the monkey chord,
% 1/9 = beyond 2/8 by half the gap chord. For every configuration (array x
% rotation) the 9 angles are rebuilt here (checked against the shown
% positions); the true RF centre (array median, y flipped) is converted to
% a continuous position u by its angle around s (piecewise linear between
% the 9 position angles) and assigned to the nearest position.
% Only the label changes: same stimuli, channels, trials and pooling.
%
% Pooling as fig4a_surface.m (CHAN_SET 'all', POOL 'array'): channels of
% the targeted array (SNR >= SNR_TH), mean over stimuli per position and
% attention condition, mean per array, then over arrays; baseline (< 0 ms)
% subtracted; modulation = fg 2 - fg 1 (crocodile = RF object attended).
% Responses: fig4_proj_cache_F.mat (correct trials, 10-ms bins).
%
% Inputs (workspace, optional): SNR_TH, OUT_DIR
% Output: results/fig4/fig4a_surface_true_F_{design,true}.{png,pdf},
%         fig4a_surface_true_F.mat, fig4a_surface_true_F_labels.png

if ~exist('SNR_TH', 'var'), SNR_TH = 2; end
if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
M = 'F';
CODE_DIR = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\';
CLIM = 0.15; ZLIM = 0.3; T_PLOT = [-100 500];

Gm = load(fullfile(OUT_DIR, sprintf('fig4_proj_geom_%s.mat', M))); G = Gm.G; tpl = Gm.tpl;
D = load(fullfile(OUT_DIR, sprintf('fig4_proj_cache_%s.mat', M)));
assert(isequal(D.z(:), G.z(:)), 'stimulus order differs');
rfD = fig4_proj_rf(M, 'design'); rfT = fig4_proj_rf(M, 'true');
arrays = unique(G.array)';
cD = nan(8, 1); cT = nan(8, 1);
for a = arrays
    ch = 64 * (a - 1) + (1:64); ok = all(isfinite(rfD(ch, :)), 2);
    cD(a) = median(rfD(ch(ok), 1)) + 1i * median(rfD(ch(ok), 2));
    cT(a) = median(rfT(ch(ok), 1)) + 1i * median(rfT(ch(ok), 2));
end
poseM = @(i) struct('a', G.aM(i), 'b', G.bM(i), 'r', G.refl(i));
poseC = @(i) struct('a', G.aC(i), 'b', G.bC(i), 'r', false);
s0 = tpl.cueC(1);                                   % start cue s, crocodile frame

%% rebuild the 9 position angles per configuration
cfgKey = [G.array, round(G.angle * 100)];
[uk, ~, gk] = unique(cfgKey, 'rows');
nCfg = size(uk, 1);
TH = nan(nCfg, 9); Rcf = nan(nCfg, 1); chk = nan(numel(G.z), 1);
phi = linspace(-pi, pi, 7201); phi(end) = [];
i3 = find(G.pos == 3);                              % pos 3 = template RF, identical in all stimuli
w3all = arrayfun(@(i) inv_(cD(G.array(i)), poseC(i)), i3);
W3 = median(real(w3all)) + 1i * median(imag(w3all));
fprintf('template RF (pos 3) in crocodile frame: (%.1f, %.1f), spread %.2f units\n', real(W3), imag(W3), max(abs(w3all - W3)));
for k = 1:nCfg
    rows = find(gk == k);
    i0 = rows(1); a = uk(k, 1);
    w3 = W3;                                        % position 3 = template RF (crocodile frame)
    R = abs(w3 - s0); Rcf(k) = R;
    circ = s0 + R * exp(1i * phi);
    monk = inv_(fwd(tpl.wM, poseM(i0)), poseC(i0));    % monkey outline in the crocodile frame
    inC = inpolygon(real(circ), imag(circ), real(tpl.wC), imag(tpl.wC));
    inM = inpolygon(real(circ), imag(circ), real(monk), imag(monk));
    xc = crossings(phi, inC); xm = crossings(phi, inM);
    if numel(xc) < 2 || numel(xm) < 2, continue; end
    pc = s0 + R * exp(1i * xc(1:2)); pm = s0 + R * exp(1i * xm(1:2));
    dd = abs(pc(:) - pm(:).');                       % 2 x 2 chord distances
    [dmin, im] = min(dd(:)); [ic4, im6] = ind2sub([2 2], im);
    th3 = angle(w3 - s0);
    th4 = xc(ic4); th2 = xc(3 - ic4); th6 = xm(im6); th8 = xm(3 - im6);
    th5 = midang(th4, th6); th7 = midang(th6, th8);
    dth = 2 * asin(min(1, dmin / 4 / R));            % chord dmin/2 -> angle
    th1 = th2 - sign(angdiff_(th4, th2)) * dth;     % beyond 2, away from 4
    th9 = th8 - sign(angdiff_(th6, th8)) * dth;     % beyond 8, away from 6
    th = [th1 th2 th3 th4 th5 th6 th7 th8 th9];
    TH(k, :) = th3 + unwrapRel(th - th3);
    % check: designed RF of every shown image against its rebuilt position
    for i = rows'
        w = inv_(cD(a), poseC(i));
        chk(i) = abs(w - (s0 + R * exp(1i * TH(k, G.pos(i))))) * abs(G.aC(i));   % screen px
    end
end
okCfg = all(isfinite(TH), 2);
fprintf('\n%d configurations, %d rebuilt; designed RF vs rebuilt position: median %.2f px, max %.2f px\n', ...
    nCfg, sum(okCfg), median(chk, 'omitnan'), max(chk));
bad = chk > 3;
if any(bad), fprintf('  %d stimuli off by > 3 px (positions %s)\n', sum(bad), mat2str(unique(G.pos(bad))')); end

%% continuous true position of the targeted RF
uT = nan(numel(G.z), 1); uD = uT; rho = uT;
for i = 1:numel(G.z)
    k = gk(i); if ~okCfg(k), continue; end
    a = G.array(i); th = TH(k, :);
    if ~issorted(th), [ths, o] = sort(th); else, ths = th; o = 1:9; end
    for f = 1:2
        if f == 1, c = cD(a); else, c = cT(a); end
        w = inv_(c, poseC(i));
        t = angle(w - s0); t = th(3) + unwrapRel(t - th(3));
        u = interp1(ths, o, t, 'linear', 'extrap');
        if f == 1, uD(i) = u; else, uT(i) = u; rho(i) = (abs(w - s0) - Rcf(k)) * abs(G.aC(i)); end
    end
end
fprintf('designed u vs label: max |u - pos| = %.3f\n', max(abs(uD - G.pos), [], 'omitnan'));
posT = round(uT); posT(posT < 1 | posT > 9 | ~isfinite(posT)) = NaN;
fprintf('true RF: off the arc by %s px (median, 5-95%%); position label changed for %d of %d stimuli\n', ...
    mat2str(round(prctile(rho, [50 5 95]))), sum(posT ~= G.pos & G.fg == 1), sum(G.fg == 1));
TR = accumarray([G.pos(G.fg == 1 & isfinite(posT)), posT(G.fg == 1 & isfinite(posT))], 1, [9 9]);
disp('designed (rows) -> true (columns), geometries:'); disp(TR);

%% surfaces
tb = double(D.tbin(:))';
good = D.SNR_day(:) >= SNR_TH;
LAB = {G.pos, posT}; NAME = {'design', 'true'};
res = struct();
for L = 1:2
    lab = LAB{L};
    sig = nan(9, 2, numel(tb)); nChan = zeros(1, 9); arrAt = cell(1, 9); nStim = zeros(9, 2);
    for p = 1:9
        per = [];
        for a = arrays
            ch = find(good & ((1:512)' > 64 * (a - 1)) & ((1:512)' <= 64 * a));
            s1 = find(G.array == a & lab == p & G.fg == 1 & D.nTr > 0);
            s2 = find(G.array == a & lab == p & G.fg == 2 & D.nTr > 0);
            if isempty(s1) || isempty(s2) || isempty(ch), continue; end
            m1 = mean(mean(double(D.stimMean(ch, s1, :)), 2), 1);
            m2 = mean(mean(double(D.stimMean(ch, s2, :)), 2), 1);
            per = cat(1, per, [squeeze(m1)'; squeeze(m2)']);   %#ok<AGROW> 2 rows per array
            nChan(p) = nChan(p) + numel(ch); arrAt{p}(end + 1) = a; nStim(p, :) = nStim(p, :) + [numel(s1) numel(s2)];
        end
        if isempty(per), continue; end
        sig(p, 1, :) = movmean(mean(per(1:2:end, :), 1), 3);
        sig(p, 2, :) = movmean(mean(per(2:2:end, :), 1), 3);
    end
    base = tb < 0;
    sigB = sig - mean(sig(:, :, base), 3);
    modu = squeeze(sigB(:, 2, :) - sigB(:, 1, :));
    late = tb >= 200 & tb <= 500;
    fprintf('\n%s labels: pos | arrays | chans | stimuli fg1/fg2 | modulation 200-500 ms\n', NAME{L});
    for p = 1:9
        fprintf('   %d | %-9s | %3d | %2d / %2d | %+.3f\n', p, mat2str(arrAt{p}), nChan(p), nStim(p, :), mean(modu(p, late), 'omitnan'));
    end
    res.(NAME{L}) = struct('sig', sig, 'modu', modu, 'nChan', nChan, 'arrAt', {arrAt}, 'nStim', nStim);
end

% check: design labels on this cache vs the original fig4a_surface_F_all_array
O = load(fullfile(OUT_DIR, 'fig4a_surface_F_all_array.mat'));
otb = double(O.tb(:))';
oi = interp1(otb, O.modu', tb)';                       % 1-ms -> 10-ms bin centres
okT = tb >= -100 & tb <= 490;
r = arrayfun(@(p) corr(oi(p, okT)', res.design.modu(p, okT)', 'rows', 'complete'), 1:9);
fprintf('\nrebuilt design surface vs original fig4a_surface_F_all_array: r per position %s\n', mat2str(r, 2));

%% draw both surfaces with identical settings
cm = load([CODE_DIR 'cmap_3d.mat']);
tKeep = tb >= T_PLOT(1) & tb <= T_PLOT(2);
TTL = {'Designed positions (y as stored)', 'True positions (y flipped)'};
for L = 1:2
    R_ = res.(NAME{L});
    modS = smoothdata(R_.modu, 2, 'rlowess', 4);           % ~40 ms along time
    have = all(isfinite(modS), 2)';
    pp = find(have);
    yFine = 1:0.1:9;
    Z = interp1(pp, modS(have, :), yFine, 'pchip', NaN);
    [TTg, YY] = ndgrid(tb(tKeep), yFine);
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 13]);
    h = surf(TTg, YY, Z(:, tKeep)'); h.EdgeColor = 'none'; shading interp
    colormap(cm.cmap_3d); clim([-CLIM CLIM]); hold on
    for p = pp
        plot3(tb(tKeep), p * ones(1, sum(tKeep)), modS(p, tKeep), 'k', 'LineWidth', 0.75);
    end
    axis([T_PLOT 0.5 9.5 -ZLIM ZLIM]); view([-61 42]);
    set(gca, 'YDir', 'reverse', 'XTick', -100:100:500, 'YTick', 1:9, 'ZTick', [-CLIM 0 CLIM], ...
        'FontName', 'Arial', 'FontSize', 7, 'TickDir', 'out', 'Box', 'off', 'Color', 'none');
    grid off
    xlabel('Time (ms)', 'FontSize', 8); ylabel('Position', 'FontSize', 8); zlabel('Modulation', 'FontSize', 8);
    nc = R_.nChan(R_.nChan > 0);
    title(sprintf('monkey F, %s, N = %d-%d', TTL{L}, min(nc), max(nc)), 'FontSize', 8, 'FontWeight', 'normal');
    set(fig, 'Renderer', 'painters');
    tag = sprintf('fig4a_surface_true_F_%s', NAME{L});
    exportgraphics(fig, fullfile(OUT_DIR, [tag '.png']), 'Resolution', 300);
    exportgraphics(fig, fullfile(OUT_DIR, [tag '.pdf']), 'ContentType', 'vector');
    close(fig);
end

% late-window profile, both labellings
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 9 6.5]); hold on
cols = [0.64 0.44 0.04; 0.71 0.16 0.11];
for L = 1:2
    v = mean(res.(NAME{L}).modu(:, late), 2, 'omitnan');
    plot((1:9) + (L - 1.5) * 0.08, v, '-o', 'Color', cols(L, :), 'MarkerFaceColor', cols(L, :), 'MarkerSize', 3.5, ...
        'LineWidth', 1.2, 'DisplayName', TTL{L});
end
yline(0, 'Color', [.78 .78 .78]);
xline([1.5 4.5 5.5 8.5], ':', 'Color', [.6 .6 .6], 'HandleVisibility', 'off');
set(gca, 'XTick', 1:9, 'XLim', [0.5 9.5], 'TickDir', 'out', 'FontName', 'Arial', 'FontSize', 7, 'Box', 'off');
xlabel('Position (2-4 attended crocodile, 6-8 distractor monkey)', 'FontSize', 8);
ylabel('Modulation 200-500 ms', 'FontSize', 8);
legend('Location', 'southwest', 'Box', 'off', 'FontSize', 6.5);
exportgraphics(fig, fullfile(OUT_DIR, 'fig4a_surface_true_F_profile.png'), 'Resolution', 300);
exportgraphics(fig, fullfile(OUT_DIR, 'fig4a_surface_true_F_profile.pdf'), 'ContentType', 'vector');
close(fig);

save(fullfile(OUT_DIR, 'fig4a_surface_true_F.mat'), 'res', 'uT', 'uD', 'rho', 'posT', 'TR', 'TH', 'Rcf', 'chk', 'tb', 'SNR_TH');
fprintf('saved fig4a_surface_true_F_*\n');

%% helpers
function x = crossings(phi, in)
% angles where membership changes along the circle (cyclic)
d = find(in ~= circshift(in, -1));
x = phi(d) + (phi(2) - phi(1)) / 2;
x = x(:)';
end

function m = midang(a, b)
m = a + angdiff_(b, a) / 2;
end

function d = angdiff_(a, b)
d = angle(exp(1i * (a - b)));
end

function v = unwrapRel(d)
v = angle(exp(1i * d));
end

function p = fwd(w, ps)
if ps.r, w = conj(w); end
p = ps.a * w + ps.b;
end

function w = inv_(p, ps)
w = (p - ps.b) / ps.a;
if ps.r, w = conj(w); end
end
