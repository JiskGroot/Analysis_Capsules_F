%% beyond_target.m
% Does attentional modulation leave the target object and spread into the
% background until the RF sees the distractor, or does it stay inside the
% target? (2026-11-19)
%
% Why not the division-line cross-section: T - D compares the same picture
% with the two animals' roles swapped, so a location that is equally related
% to both animals has expected T - D = 0 for ANY growth-cone rule. Profiles
% anchored on the division line are therefore forced through zero midway.
% Here the anchor is the target's own outline and the distractor only enters
% through whether the RF disc reaches it.
%
% Observation = site x layout (lines SNR). Reference animal R = the animal the
% RF centre is on, or (background) the nearer one; v = late(R target) -
% late(other animal target) (same picture, same site).
%   x       = signed distance of the RF centre from R's outline, in RF radii
%             (negative inside R; x > 1: RF disc entirely off R)
%   sees D  = RF disc reaches the other animal (any disc point on it)
% Excluded: RF centre inside the other animal; RF disc touching the overlap
% of the two animals (the swap changes which animal is on top there, a
% stimulus difference rather than attention).
% Classes:  "clean" = disc does not reach the other animal (black curves)
%           "sees D" = disc reaches the other animal (purple curves)
% Prediction  object-bound : clean curve falls to 0 once x > 1 (RF sees only background)
%             spreads until the distractor is seen : clean curve stays up for x > 1,
%             and the drop comes with "sees D", not with leaving the target.
% Key number: clean background-only modulation (x 1.5-4) as a fraction of the
% clean on-target modulation (x -3..-1); site bootstrap; per pool and area;
% early window (40-100 ms) as stimulus control.
%
% Output: results/dataset_pooling/gap/beyond_target/
%   bt_profiles.png/.pdf, bt_obs_<SEL>.mat, bt_log.txt
% Inputs (workspace, optional): SEL ('lines'), NBOOT, REBUILD

if ~exist('SEL', 'var'), SEL = 'lines'; end
if ~exist('NBOOT', 'var'), NBOOT = 1000; end
if ~exist('REBUILD', 'var'), REBUILD = false; end
SNR_TH = struct('N', 0.7, 'F', 0.5);
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
CACHE = fullfile(OUT, 'sameobj', 'cache'); FIG = fullfile(OUT, 'gap', 'beyond_target');
if ~isfolder(FIG), mkdir(FIG); end
POOL.grey = {'comp_nat', 'nat_9pos4'};
POOL.city = {'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
POOL.jungle = {'comp_back100_jungle', 'comp_half_jungle'};
PN = fieldnames(POOL);
AREAS = {'V1', 'V4', 'IT'};
[gx, gy] = meshgrid(linspace(-1, 1, 11)); in_ = gx .^ 2 + gy .^ 2 <= 1; DISC = gx(in_) + 1i * gy(in_);
th = exp(1i * linspace(0, 2 * pi, 37)); DISC = [DISC; th(1:end - 1).'];          % filled disc + rim
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
diary(fullfile(FIG, 'bt_log.txt')); diary on
fprintf('\n==== beyond_target %s  SEL %s ====\n', datestr(now), SEL);
rng(1);

%% ---------------- observations ----------------
fo = fullfile(FIG, sprintf('bt_obs_%s.mat', SEL));
if isfile(fo) && ~REBUILD
    load(fo, 'X');
else
    X = cell(0, 1);
    for ip = 1:numel(PN)
        SETS = POOL.(PN{ip});
        for k = 1:numel(SETS)
            tag = SETS{k}; ds = regexprep(tag, '_jungle$', '');
            for M = 'NF'
                L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, tag)), 'Dk'); Dk = L_.Dk;
                R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim'); st = R.stim; TPL = Dk.TPL;
                s = Dk.site;
                switch SEL
                    case 'lines', pass = s.snr >= SNR_TH.(M) & ~s.noisy;
                    case 'day5',  pass = s.snrDay >= 5 & ~s.noisy;
                end
                Lv = @(rw, g) Dk.L(sub2ind(size(Dk.L), rw, g)); Ev = @(rw, g) Dk.E(sub2ind(size(Dk.E), rw, g));
                key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
                i2 = find(st.fg == 2 & Dk.cnt > 0); i1 = find(st.fg == 1 & Dk.cnt > 0);
                [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
                keep = find(pass); z = s.c(keep); r = s.r(keep); rw = s.row(keep); n = numel(keep);
                Dp = z + r .* DISC.';
                for j = 1:size(pairs, 1)
                    g2 = pairs(j, 1); g1 = pairs(j, 2);
                    [pP, pS] = polys(st, g2, TPL);
                    iP = reshape(inpolygon(real(Dp(:)), imag(Dp(:)), real(pP), imag(pP)), size(Dp));
                    iS = reshape(inpolygon(real(Dp(:)), imag(Dp(:)), real(pS), imag(pS)), size(Dp));
                    ov = any(iP & iS, 2);                                   % disc touches the overlap
                    cP = inpolygon(real(z), imag(z), real(pP), imag(pP)); cS = inpolygon(real(z), imag(z), real(pS), imag(pS));
                    dP = near_poly(z, pP); dS = near_poly(z, pS);
                    refP = (cP & ~cS) | (~cP & ~cS & dP <= dS);              % reference animal = P
                    refS = (cS & ~cP) | (~cP & ~cS & dS < dP);
                    ok = ~ov & (refP | refS);
                    if ~any(ok), continue; end
                    m = Lv(rw, g2 * ones(n, 1)) - Lv(rw, g1 * ones(n, 1)); mE = Ev(rw, g2 * ones(n, 1)) - Ev(rw, g1 * ones(n, 1));
                    sg = refP - refS;                                       % +1: P is reference (P target = g2)
                    dR = dP; dR(refS) = dS(refS); inR = (cP & refP) | (cS & refS);
                    x = dR ./ r; x(inR) = -x(inR);
                    fR = mean(iP, 2); fR(refS) = mean(iS(refS, :), 2);
                    fO = mean(iS, 2); fO(refS) = mean(iP(refS, :), 2);
                    dO = dS; dO(refS) = dP(refS);
                    o = find(ok); no = numel(o);
                    X{end + 1, 1} = table(repmat(string(PN{ip}), no, 1), repmat(string(M), no, 1), repmat(k, no, 1), s.ch(keep(o)), s.area(keep(o)), ...
                        j * ones(no, 1), x(o), dO(o) ./ r(o), fR(o), fO(o), sg(o) .* m(o), sg(o) .* mE(o), ...
                        'VariableNames', {'pool', 'M', 'k', 'ch', 'area', 'lay', 'x', 'xO', 'fR', 'fO', 'v', 'vE'}); %#ok<AGROW>
                end
                fprintf('built %s %s %s\n', PN{ip}, M, tag);
            end
        end
    end
    X = vertcat(X{:});
    save(fo, 'X', 'SEL');
end
X.site = X.M + "_" + string(X.k) + "_" + string(X.ch);
X.seesD = X.fO > 0;
X.clr = X.xO - 1;                                   % clearance: RF edge to distractor outline (RF radii)

%% ---------------- numbers ----------------
RES = struct();
for ip = 1:numel(PN)
    for a = 1:3
        q = X(X.pool == PN{ip} & X.area == a, :);
        on = ~q.seesD & q.x <= -1 & q.x >= -3;                     % RF well inside the target, distractor not in RF
        bg = ~q.seesD & q.x >= 1.5 & q.x <= 4;                      % RF sees only background
        near = ~q.seesD & q.x >= 1 & q.x <= 2 & q.clr <= 1;         % same distance from target, distractor just outside the RF
        far = ~q.seesD & q.x >= 1 & q.x <= 2 & q.clr > 2;           % same distance from target, distractor > 2 radii beyond the RF edge
        [r_, mOn, mBg] = ratio_boot(q, on, bg, 'v', NBOOT);
        [~, eOn, eBg] = ratio_boot(q, on, bg, 'vE', 0);
        [~, mFar, mNear, dNF] = ratio_boot(q, far, near, 'v', NBOOT);
        [~, eFar, eNear] = ratio_boot(q, far, near, 'vE', 0);
        R_ = struct('ratio', r_, 'on', mOn, 'bg', mBg, 'eOn', eOn, 'eBg', eBg, 'far', mFar, 'near', mNear, 'dNF', dNF, 'eFar', eFar, 'eNear', eNear, ...
            'nOn', numel(unique(q.site(on))), 'nBg', numel(unique(q.site(bg))), 'nNear', numel(unique(q.site(near))), 'nFar', numel(unique(q.site(far))));
        RES.(PN{ip})(a) = R_;
        fprintf('%-6s %s: on-target %+.3f [%+.3f %+.3f] (%d sites) | background-only %+.3f [%+.3f %+.3f] (%d sites) = %.0f%% [%.0f %.0f] | early on %+.3f bg %+.3f\n', ...
            PN{ip}, AREAS{a}, mOn, R_.nOn, mBg, R_.nBg, 100 * r_, eOn(1), eBg(1));
        fprintf('          x 1-2: distractor > 2 radii away %+.3f [%+.3f %+.3f] (%d sites) | distractor just outside RF %+.3f [%+.3f %+.3f] (%d sites) | near - far %+.3f [%+.3f %+.3f] | early far %+.3f near %+.3f\n', ...
            mFar, R_.nFar, mNear, R_.nNear, dNF, eFar(1), eNear(1));
    end
end

%% ---------------- figure ----------------
XE = -3:0.5:6; xc = XE(1:end - 1) + 0.25;
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 32 20], 'Color', 'w');
% schematic
ax = axes(fig, 'Units', 'centimeters', 'Position', [0.4 13.2 6.2 5.6]); hold(ax, 'on'); axis(ax, 'equal'); axis(ax, 'off');
rectangle(ax, 'Position', [-4 -1.5 4 3], 'FaceColor', CT, 'EdgeColor', 'none', 'Curvature', 0.3);
rectangle(ax, 'Position', [4.2 -1.5 3 3], 'FaceColor', CD, 'EdgeColor', 'none', 'Curvature', 0.3);
cx = [-2 0.5 1.9 3.4]; cl = {'k', 'k', 'k', CD}; lb = {'on target', 'target edge', 'only background', 'distractor just outside'};
for i = 1:4
    plot(ax, cx(i) + 0.8 * real(th), 0.8 * imag(th), '-', 'Color', cl{i}, 'LineWidth', 1.2); plot(ax, cx(i), 0, '.', 'Color', cl{i}, 'MarkerSize', 10);
    yy = [1.2 -1.2 1.2 -1.2]; xo = [0 0.3 0 -0.3]; ha = {'center', 'right', 'center', 'left'}; text(ax, cx(i) + xo(i), yy(i), lb{i}, 'FontSize', 6, 'HorizontalAlignment', ha{i}, 'VerticalAlignment', 'middle', 'Color', cl{i}, 'BackgroundColor', 'w', 'Margin', 0.5);
end
plot(ax, [0 0], [-2.1 -1.6], 'k-'); text(ax, 0, -2.4, 'x = 0', 'FontSize', 6.5, 'HorizontalAlignment', 'center');
plot(ax, [0.8 0.8] + 0, [-2.1 -1.6], 'k-'); text(ax, 1.4, -2.4, 'x = 1', 'FontSize', 6.5, 'HorizontalAlignment', 'center');
text(ax, -3.5, -1.9, 'target', 'FontSize', 7, 'Color', CT, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
text(ax, 5.7, -1.9, 'distractor', 'FontSize', 7, 'Color', CD, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
xlim(ax, [-4.2 7.4]); ylim(ax, [-2.8 2.4]);
title(ax, 'x = RF centre to target outline, in RF radii', 'FontSize', 8, 'FontWeight', 'normal');
for ip = 1:numel(PN)
    for a = 1:3
        q = X(X.pool == PN{ip} & X.area == a, :);
        ax = axes(fig, 'Units', 'centimeters', 'Position', [8.0 + (a - 1) * 6.6, 13.6 - (ip - 1) * 6.2, 5.6, 4.6]); hold(ax, 'on');
        g = ~q.seesD & q.clr > 1;  [mu, lo, hi] = prof(q.site(g), q.M(g), q.v(g), q.x(g), XE, NBOOT); band(ax, xc, mu, lo, hi, [0.1 0.1 0.1]);
        g = ~q.seesD & q.clr <= 1; [mu, lo, hi] = prof(q.site(g), q.M(g), q.v(g), q.x(g), XE, NBOOT); band(ax, xc, mu, lo, hi, CD);
        g = ~q.seesD; [mu] = prof(q.site(g), q.M(g), q.vE(g), q.x(g), XE, 0); plot(ax, xc, mu, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1);
        yl = ylim(ax);
        patch(ax, [1 6 6 1], yl([1 1 2 2]), [0.5 0.5 0.5], 'FaceAlpha', 0.07, 'EdgeColor', 'none');
        patch(ax, [-3 0 0 -3], yl(1) + [0 0 0.05 0.05] * diff(yl), CT, 'EdgeColor', 'none'); ylim(ax, yl);
        xline(ax, 0, '-', 'Color', [0.6 0.6 0.6]); xline(ax, 1, '--', 'Color', [0.6 0.6 0.6]); yline(ax, 0, 'Color', [0.78 0.78 0.78]);
        xlim(ax, [-3 6]); fmt(ax);
        R_ = RES.(PN{ip})(a);
        text(ax, 0.98, 0.97, sprintf('background-only: %.0f%% [%.0f %.0f]\nnear - far distractor: %+.3f [%+.3f %+.3f]', 100 * R_.ratio, R_.dNF), 'Units', 'normalized', 'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'top', 'FontSize', 6.5);
        if ip == 1, title(ax, AREAS{a}, 'FontSize', 9, 'FontWeight', 'normal'); end
        if a == 1, ylabel(ax, sprintf('%s\nT - D (late)', PN{ip}), 'FontSize', 8); end
        if ip == numel(PN), xlabel(ax, 'x (RF radii from target outline)', 'FontSize', 7); end
    end
    % summary bars
    ax = axes(fig, 'Units', 'centimeters', 'Position', [28.0, 13.6 - (ip - 1) * 6.2, 3.6, 4.6]); hold(ax, 'on');
    for a = 1:3
        R_ = RES.(PN{ip})(a);
        if ~isfinite(R_.ratio(1)), continue; end
        bar(ax, a, 100 * R_.ratio(1), 0.6, 'FaceColor', [0.35 0.35 0.35], 'EdgeColor', 'none');
        plot(ax, [a a], 100 * R_.ratio(2:3), 'k-', 'LineWidth', 1);
    end
    yline(ax, 0, 'Color', [0.78 0.78 0.78]); yline(ax, 100, ':', 'Color', [0.6 0.6 0.6]);
    set(ax, 'XTick', 1:3, 'XTickLabel', AREAS); xlim(ax, [0.4 3.6]); fmt(ax);
    ylabel(ax, 'background-only / on-target (%)', 'FontSize', 7);
end
annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [0.3 1.0 6.3 11.5], 'EdgeColor', 'none', 'FontSize', 7, 'String', ...
    {'T - D at each RF (late 200-500 ms), lines SNR, N + F = mean of monkeys, 95% CI over sites.', '', ...
    'RF discs never reach the distractor. Black: distractor more than one RF radius beyond the RF edge. Purple: distractor within one radius of the RF edge (just outside the RF). Dotted: all, early 40-100 ms (stimulus control).', '', ...
    'Green bar = inside the target; shaded (x > 1) = black RFs here see only background.', '', ...
    'Object-bound: modulation falls to 0 at x > 1. Spreads into the background until the distractor is seen: stays up at x > 1, with no extra loss while the distractor is still outside the RF (purple = black at the same x).', '', ...
    'Right: background-only modulation (x 1.5-4) as % of on-target modulation (x -3 to -1). Text: purple - black at x 1-2 (same distance from the target).', '', ...
    'Excluded: RF centre on the other animal; RF disc touching the overlap of the two animals (depth order changes with the swap).'});
exportgraphics(fig, fullfile(FIG, 'bt_profiles.png'), 'Resolution', 200);
exportgraphics(fig, fullfile(FIG, 'bt_profiles.pdf'), 'ContentType', 'vector'); close(fig);
save(fullfile(FIG, 'bt_results.mat'), 'RES');
diary off

%% ===================================================================
function [rt, mA, mB, dd] = ratio_boot(q, gA, gB, fld, NB)
% site means per region; mean over sites within monkey, N+F = mean of monkeys; ratio B / A.
% Paired bootstrap: one draw of sites (within monkey) used for both regions.
mA = [NaN NaN NaN]; mB = mA; rt = mA; dd = mA;
if ~any(gA) || ~any(gB), return; end
[u, ~, sid] = unique(q.site); mk = 1 + (extractBefore(u, "_") == "F"); ns = numel(u);
a = accumarray(sid(gA), q.(fld)(gA), [ns 1], @mean, NaN); b = accumarray(sid(gB), q.(fld)(gB), [ns 1], @mean, NaN);
w = ones(ns, 1); pa = wpool(a, mk, w); pb = wpool(b, mk, w);
mA(1) = pa; mB(1) = pb; rt(1) = pb / pa; dd(1) = pb - pa;
if NB == 0, return; end
bs = nan(NB, 3);
for i = 1:NB, w = rsw(mk); x1 = wpool(a, mk, w); x2 = wpool(b, mk, w); bs(i, :) = [x1 x2 x2 / x1]; end
mA(2:3) = prctile(bs(:, 1), [2.5 97.5]); mB(2:3) = prctile(bs(:, 2), [2.5 97.5]); rt(2:3) = prctile(bs(:, 3), [2.5 97.5]);
dd(2:3) = prctile(bs(:, 2) - bs(:, 1), [2.5 97.5]);
end

function m = wpool(v, mk, w)
% weighted (bootstrap counts) mean over sites with data, per monkey (>= 3 sites), then mean of monkeys
c = [];
for M = 1:2
    s = mk == M & isfinite(v) & w > 0;
    if nnz(s) >= 3, c(end + 1) = sum(w(s) .* v(s)) / sum(w(s)); end %#ok<AGROW>
end
m = mean(c); if isempty(c), m = NaN; end
end

function w = rsw(mk)
% bootstrap counts: resample sites within monkey
w = zeros(numel(mk), 1);
for M = 1:2
    s = find(mk == M); if isempty(s), continue; end
    w = w + accumarray(s(randi(numel(s), numel(s), 1)), 1, [numel(mk) 1]);
end
end

function [mu, lo, hi] = prof(site, M, v, x, E, NB)
nb = numel(E) - 1; mu = nan(1, nb); lo = mu; hi = mu;
[~, ~, b] = histcounts(x, E);
for i = 1:nb
    g = b == i; if nnz(g) < 20, continue; end
    [u, ~, gg] = unique(site(g)); sm = accumarray(gg, v(g), [], @mean); mk = 1 + (extractBefore(u, "_") == "F");
    if numel(sm) < 5, continue; end
    mu(i) = wpool(sm, mk, ones(numel(sm), 1));
    if NB == 0, continue; end
    bs = zeros(NB, 1); for k = 1:NB, bs(k) = wpool(sm, mk, rsw(mk)); end
    lo(i) = prctile(bs, 2.5); hi(i) = prctile(bs, 97.5);
end
end

function band(ax, x, mu, lo, hi, col)
ok = isfinite(mu) & isfinite(lo); if ~any(ok), return; end
d = diff([0 ok 0]); s0 = find(d == 1); e0 = find(d == -1) - 1;
for r = 1:numel(s0)
    k = s0(r):e0(r);
    if numel(k) > 1, fill(ax, [x(k) fliplr(x(k))], [lo(k) fliplr(hi(k))], col, 'EdgeColor', 'none', 'FaceAlpha', 0.15); end
    plot(ax, x(k), mu(k), '-', 'Color', col, 'LineWidth', 1.5);
end
end

function fmt(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.5);
end

function [pP, pS] = polys(st, gi, TPL)
cP = st.cls(gi); cS = 3 - cP;
pP = st.aP(gi) * TPL(cP).w + st.bP(gi);
if st.refl(gi), pS = st.aS(gi) * conj(TPL(cS).w) + st.bS(gi); else, pS = st.aS(gi) * TPL(cS).w + st.bS(gi); end
pP = pP(:); pS = pS(:);
end

function d = near_poly(p, poly)
a = poly(:); b = a([2:end 1]); ab = b - a; L2 = abs(ab) .^ 2; L2(L2 == 0) = eps;
d = inf(numel(p), 1);
for s = 1:numel(a)
    t = real((p - a(s)) .* conj(ab(s))) / L2(s); t = min(max(t, 0), 1);
    d = min(d, abs(p - (a(s) + t * ab(s))));
end
end
