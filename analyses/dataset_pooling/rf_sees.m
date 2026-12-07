%% rf_sees.m
% Simple test: does attentional modulation stay inside the target object, or
% does it extend into the background around it? (2026-11-20)
%
% Idea: walk an RF out of an animal. For every site x picture, classify the RF
% disc by what it covers, relative to one animal A (each animal in turn):
%   1  on A          disc entirely on A
%   2  edge, mostly A     50-99 % of disc on A, rest background
%   3  edge, mostly bg     1-49 % of disc on A, rest background
%   4  background, close   disc entirely background, nearer to A, RF edge <= 1 RF radius from A
%   5  background, further disc entirely background, nearer to A, RF edge 1-3 RF radii from A
% In all classes the disc does not touch the other animal (the RF never sees
% the distractor) or the overlap of the two animals.
% Response traces: same site, same picture, A = target (green) vs A = distractor
% (purple; the other animal traced). Modulation = late (200-500 ms) difference.
%
% Predictions
%   object-bound : modulation follows the fraction of the RF on A (dashed line
%                  in the summary = mean disc fraction x on-object modulation);
%                  classes 4 and 5 ~ 0.
%   spreads into the background : classes 4 / 5 clearly above 0.
% Limit: T - D is blind to background labelled in BOTH conditions (e.g. a fill of
% the whole background that stops only at the other animal): such a fill cancels.
%
% Pools: grey = comp_nat, nat_9pos4; scene = comp_back100, comp_half (city and
% jungle trials together), back_grid4, back_grid_half_NEW1. Sites: lines SNR.
% Stats: site means; mean over sites within monkey, N+F = mean of monkeys;
% 95% CI by bootstrapping sites within monkey.
%
% Output: results/dataset_pooling/gap/rf_sees/
%   rfs_examples.png, rfs_traces_grey.png, rfs_traces_scene.png, rfs_summary.png,
%   rfs_log.txt, rfs_sites.mat

if ~exist('REBUILD', 'var'), REBUILD = false; end
NB = 1000;
SNR_TH = struct('N', 0.7, 'F', 0.5);
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
CACHE = fullfile(OUT, 'sameobj', 'cache'); FIG = fullfile(OUT, 'gap', 'rf_sees');
if ~isfolder(FIG), mkdir(FIG); end
POOL.grey = {'comp_nat', 'nat_9pos4'};
POOL.scene = {'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
PN = fieldnames(POOL); AREAS = {'V1', 'V4', 'IT'};
CLS = {'on A', 'edge, mostly A', 'edge, mostly bg', 'bg, close', 'bg, further'};
CLS2 = {'RF on object', 'RF on edge (>50% object)', 'RF on edge (<50% object)', 'background, close', 'background, further'};
NC = 5;
[gx, gy] = meshgrid(linspace(-1, 1, 15)); in_ = gx .^ 2 + gy .^ 2 <= 1; DISC = gx(in_) + 1i * gy(in_);
th = exp(1i * linspace(0, 2 * pi, 49)); DISC = [DISC; th(1:end - 1).'];
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62]; CG = [0.1 0.1 0.1]; CS = [0.20 0.45 0.75];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
diary(fullfile(FIG, 'rfs_log.txt')); diary on
fprintf('\n==== rf_sees %s ====\n', datestr(now));
rng(1);

%% ---------------- build: per site x class mean traces ----------------
fo = fullfile(FIG, 'rfs_sites.mat');
if isfile(fo) && ~REBUILD
    load(fo, 'S', 'O', 'tb');
else
    S = cell(0, 1); O = cell(0, 1);
    for ip = 1:numel(PN)
        SETS = POOL.(PN{ip});
        for k = 1:numel(SETS)
            ds = SETS{k};
            for M = 'NF'
                L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = L_.Dk; TPL = Dk.TPL;
                R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'stimMean', 'tbin'); R = add_hi(R, OUT, M, ds);
                st = R.stim; tb = R.tbin; nb = numel(tb);
                s = Dk.site; pass = s.snr >= SNR_TH.(M) & ~s.noisy;
                key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
                i2 = find(st.fg == 2 & Dk.cnt > 0); i1 = find(st.fg == 1 & Dk.cnt > 0);
                [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
                keep = find(pass); z = s.c(keep); r = s.r(keep); rw = s.ch(keep); n = numel(keep);
                Dp = z + r .* DISC.';
                TT = zeros(n, NC, nb); DD = TT; NN = zeros(n, NC); FA = NN;
                ob = cell(0, 1);
                for j = 1:size(pairs, 1)
                    g2 = pairs(j, 1); g1 = pairs(j, 2);
                    [pP, pS] = polys(st, g2, TPL);
                    iP = reshape(inpolygon(real(Dp(:)), imag(Dp(:)), real(pP), imag(pP)), size(Dp));
                    iS = reshape(inpolygon(real(Dp(:)), imag(Dp(:)), real(pS), imag(pS)), size(Dp));
                    ov = any(iP & iS, 2); fP = mean(iP, 2); fS = mean(iS, 2);
                    dP = near_poly(z, pP); dS = near_poly(z, pS);
                    for A = 1:2                                  % 1: A = P (target in g2), 2: A = S (target in g1)
                        if A == 1, fA = fP; fO = fS; dA = dP; dO = dS; gT = g2; gD = g1;
                        else,      fA = fS; fO = fP; dA = dS; dO = dP; gT = g1; gD = g2; end
                        e = dA ./ r - 1;                         % RF edge to A outline, RF radii (bg RFs)
                        c = zeros(n, 1);
                        c(fA == 1) = 1;
                        c(fA >= 0.5 & fA < 1) = 2;
                        c(fA > 0 & fA < 0.5) = 3;
                        bg = fA == 0 & dA < dO;
                        c(bg & e <= 1) = 4; c(bg & e > 1 & e <= 3) = 5;
                        c(ov | fO > 0) = 0;
                        u = find(c > 0); if isempty(u), continue; end
                        xT = double(R.stimMean(rw(u), gT, :)); xD = double(R.stimMean(rw(u), gD, :));
                        ii = sub2ind([n NC], u, c(u));
                        for b = 1:nb
                            tmp = TT(:, :, b); tmp(ii) = tmp(ii) + xT(:, 1, b); TT(:, :, b) = tmp;
                            tmp = DD(:, :, b); tmp(ii) = tmp(ii) + xD(:, 1, b); DD(:, :, b) = tmp;
                        end
                        NN(ii) = NN(ii) + 1; FA(ii) = FA(ii) + fA(u);
                        ob{end + 1, 1} = [keep(u), j * ones(numel(u), 1), A * ones(numel(u), 1), c(u), e(u), fA(u), gT * ones(numel(u), 1), gD * ones(numel(u), 1)]; %#ok<AGROW>
                    end
                end
                TT = TT ./ NN; DD = DD ./ NN; FA = FA ./ NN;
                S{end + 1, 1} = table(repmat(string(PN{ip}), n, 1), repmat(string(M), n, 1), repmat(string(ds), n, 1), s.ch(keep), s.area(keep), ...
                    TT, DD, NN, FA, 'VariableNames', {'pool', 'M', 'ds', 'ch', 'area', 'T', 'D', 'n', 'fA'}); %#ok<AGROW>
                ob = vertcat(ob{:});
                O{end + 1, 1} = array2table(ob, 'VariableNames', {'site', 'lay', 'A', 'cls', 'e', 'fA', 'gT', 'gD'}); %#ok<AGROW>
                O{end}.M = repmat(string(M), height(O{end}), 1); O{end}.ds = repmat(string(ds), height(O{end}), 1);
                fprintf('built %s %s %s: %d sites, obs per class %s\n', PN{ip}, M, ds, n, mat2str(accumarray(ob(:, 4), 1, [NC 1])'));
            end
        end
    end
    S = vertcat(S{:}); O = vertcat(O{:});
    save(fo, 'S', 'O', 'tb', '-v7.3');
end
LATE = tb >= 200 & tb < 500; EARLY = tb >= 40 & tb < 100;
S.site = S.M + "_" + S.ds + "_" + string(S.ch);
S.mk = 1 + (S.M == "F");
mL = squeeze(mean(S.T(:, :, LATE) - S.D(:, :, LATE), 3));      % site x class late modulation
mE = squeeze(mean(S.T(:, :, EARLY) - S.D(:, :, EARLY), 3));

%% ---------------- numbers ----------------
RES = struct();
for ip = 1:numel(PN)
    for a = 1:3
        q = S.pool == PN{ip} & S.area == a; mk = S.mk(q); V = mL(q, :); VE = mE(q, :); F = S.fA(q, :);
        mu = nan(1, NC); pc = nan(3, NC); pcE = nan(1, NC); ns = zeros(1, NC); fexp = nan(1, NC);
        for c = 1:NC
            ns(c) = sum(isfinite(V(:, c)));
            mu(c) = wpool(V(:, c), mk, ones(size(mk)));
            fexp(c) = wpool(F(:, c), mk, ones(size(mk)));
        end
        ref = mu(1);
        bs = nan(NB, NC);
        for i = 1:NB
            w = rsw(mk); r1 = wpool(V(:, 1), mk, w);
            for c = 1:NC, bs(i, c) = 100 * wpool(V(:, c), mk, w) / r1; end
        end
        pc(1, :) = 100 * mu / ref; pc(2:3, :) = prctile(bs, [2.5 97.5]);
        for c = 1:NC, pcE(c) = 100 * wpool(VE(:, c), mk, ones(size(mk))) / ref; end
        RES.(PN{ip})(a) = struct('mu', mu, 'pc', pc, 'pcE', pcE, 'n', ns, 'fexp', fexp);
        fprintf('%-6s %s  on-object modulation %+.3f (n %d)\n', PN{ip}, AREAS{a}, ref, ns(1));
        for c = 2:NC
            fprintf('   %-18s %5.0f%% [%4.0f %4.0f]  object-bound prediction %3.0f%%  early %+4.0f%%  n %d sites\n', ...
                CLS{c}, pc(1, c), pc(2, c), pc(3, c), 100 * fexp(c), pcE(c), ns(c));
        end
    end
end
save(fullfile(FIG, 'rfs_results.mat'), 'RES', 'CLS');

%% ---------------- figure: population traces ----------------
for ip = 1:numel(PN)
    fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 18.3 12.5], 'Color', 'w');
    for a = 1:3
        q = S.pool == PN{ip} & S.area == a; mk = S.mk(q);
        yl = [inf -inf]; axs = gobjects(1, NC);
        for c = 1:NC
            T = squeeze(S.T(q, c, :)); D = squeeze(S.D(q, c, :));
            mT = nan(1, numel(tb)); mD = mT;
            for b = 1:numel(tb), mT(b) = wpool(T(:, b), mk, ones(size(mk))); mD(b) = wpool(D(:, b), mk, ones(size(mk))); end
            ax = axes(fig, 'Units', 'centimeters', 'Position', [1.4 + (c - 1) * 3.4, 9.0 - (a - 1) * 3.8, 2.9, 2.7]); hold(ax, 'on');
            patch(ax, [200 500 500 200], [-10 -10 10 10], [0.93 0.93 0.93], 'EdgeColor', 'none');
            plot(ax, tb, mD, '-', 'Color', CD, 'LineWidth', 1.2); plot(ax, tb, mT, '-', 'Color', CT, 'LineWidth', 1.2);
            v = [mT mD]; v = v(isfinite(v)); if ~isempty(v), yl = [min(yl(1), min(v)) max(yl(2), max(v))]; end
            fmt(ax); xlim(ax, [-50 500]); set(ax, 'XTick', [0 200 400]);
            if a == 1, title(ax, CLS2{c}, 'FontSize', 7, 'FontWeight', 'normal'); end
            if a < 3, set(ax, 'XTickLabel', []); else, xlabel(ax, 'Time (ms)', 'FontSize', 7); end
            if c == 1, ylabel(ax, {AREAS{a}, 'Response (norm.)'}, 'FontSize', 7); end
            text(ax, 0.98, 0.98, sprintf('n = %d', sum(isfinite(T(:, 1)))), 'Units', 'normalized', 'HorizontalAlignment', 'right', ...
                'VerticalAlignment', 'top', 'FontSize', 6, 'Color', [0.4 0.4 0.4]);
            axs(c) = ax;
        end
        if isfinite(yl(1)), pad = 0.08 * diff(yl); set(axs, 'YLim', yl + [-pad pad]); end
    end
    annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [1.2 0.05 17 0.6], 'EdgeColor', 'none', 'FontSize', 7, 'String', ...
        sprintf('%s background. Green: the animal near the RF is the target; purple: the same picture with the other animal as target. Grey band: 200-500 ms. RF never touches the other animal.', ...
        regexprep(PN{ip}, '^.', '${upper($0)}')));
    exportgraphics(fig, fullfile(FIG, sprintf('rfs_traces_%s.png', PN{ip})), 'Resolution', 250);
    close(fig);
end

%% ---------------- figure: summary ----------------
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 18.3 6.2], 'Color', 'w');
for a = 1:3
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.5 + (a - 1) * 5.9, 1.6, 5.0, 3.9]); hold(ax, 'on');
    plot(ax, [0.5 NC + 0.5], [0 0], '-', 'Color', [0.78 0.78 0.78], 'LineWidth', 0.5);
    plot(ax, [0.5 NC + 0.5], [100 100], ':', 'Color', [0.78 0.78 0.78], 'LineWidth', 0.5);
    G = RES.grey(a); Sc = RES.scene(a);
    plot(ax, 1:NC, 100 * G.fexp, '--', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.8);
    off = [-0.13 0.13]; cols = {CG, CS}; RR = {G, Sc};
    for p = 1:2
        x = (1:NC) + off(p); Q = RR{p};
        for c = 1:NC
            if Q.n(c) < 5, continue; end
            plot(ax, [x(c) x(c)], Q.pc(2:3, c), '-', 'Color', cols{p}, 'LineWidth', 0.8);
        end
        ok = Q.n >= 5;
        plot(ax, x(ok), Q.pc(1, ok), '-o', 'Color', cols{p}, 'MarkerFaceColor', cols{p}, 'MarkerSize', 3.5, 'LineWidth', 1.2);
        plot(ax, x(ok & (1:NC) > 1), Q.pcE(ok & (1:NC) > 1), 'o', 'Color', cols{p}, 'MarkerFaceColor', 'w', 'MarkerSize', 3, 'LineWidth', 0.6);
    end
    fmt(ax); xlim(ax, [0.5 NC + 0.5]); ylim(ax, [-60 140]);
    set(ax, 'XTick', 1:NC, 'XTickLabel', {'on', 'edge >50', 'edge <50', 'bg close', 'bg far'}, 'XTickLabelRotation', 30);
    title(ax, AREAS{a}, 'FontSize', 8, 'FontWeight', 'normal');
    if a == 1, ylabel(ax, 'Modulation (% of RF on object)', 'FontSize', 7); end
    if a == 3
        text(ax, 5.4, 132, 'grey', 'Color', CG, 'FontSize', 7, 'HorizontalAlignment', 'right');
        text(ax, 5.4, 118, 'scene', 'Color', CS, 'FontSize', 7, 'HorizontalAlignment', 'right');
        text(ax, 5.4, 104, 'object-bound', 'Color', [0.55 0.55 0.55], 'FontSize', 7, 'HorizontalAlignment', 'right');
        text(ax, 5.4, -50, 'open: 40-100 ms (stimulus control)', 'Color', [0.4 0.4 0.4], 'FontSize', 6, 'HorizontalAlignment', 'right');
    end
end
exportgraphics(fig, fullfile(FIG, 'rfs_summary.png'), 'Resolution', 250);
close(fig);

%% ---------------- figure: examples (one RF, several pictures) ----------------
B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];
EXS = {'F', 'comp_nat', 'comp_nat', 1, 22.85, 0; 'F', 'nat_9pos4', '9pos_nat', 2, 22.85, 0; ...
       'F', 'back_grid_half_NEW1', 'back_grid_half_NEW', 1, 25.62, 0};
SHOW = [1 3 4 5];
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 18.3 6.8 * size(EXS, 1)], 'Color', 'w');
for e = 1:size(EXS, 1)
    [M, ds, fold, aa, ppd, bk] = EXS{e, :};
    L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = L_.Dk; TPL = Dk.TPL;
    R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'stimMean', 'tbin', 'trialStim'); st = R.stim; R = add_hi(R, OUT, M, ds);
    Cv = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, ds)), 'T');
    s = Dk.site; o = O(O.M == M & O.ds == ds, :);
    % candidate sites: this area, observed in classes 1, 4 and 5; strongest on-object modulation
    q = find(S.M == M & S.ds == ds & S.area == aa); best = 0; si = 0;
    for i = q'
        if any(S.n(i, SHOW) < 2), continue; end
        m1 = mL(i, 1); if m1 > best, best = m1; si = i; end
    end
    if si == 0, fprintf('no example for %s %s area %d\n', M, ds, aa); continue; end
    srow = find(s.ch == S.ch(si), 1);
    oo = o(o.site == srow, :);
    for ci = 1:numel(SHOW)
        c = SHOW(ci); r_ = oo(oo.cls == c, :);
        if c >= 4, [~, ix] = min(abs(r_.e - median(r_.e))); else, ix = ceil(height(r_) / 2); end
        r_ = r_(ix, :);
        [pP, pS] = polys(st, r_.gT, TPL); if r_.A == 2, [pS, pP] = deal(pP, pS); end   % pP = A (target)
        zz = Cv.T.z(R.trialStim == r_.gT); I = [];
        if ~isempty(zz)
            f = sprintf('%s_stims%smonkey%s%s%s%s%03d.bmp', B, filesep, M, filesep, fold, filesep, mode(zz));
            if isfile(f), I = imread(f); if size(I, 3) == 1, I = repmat(I, 1, 1, 3); end, end
        end
        y0 = 6.8 * (size(EXS, 1) - e);
        ax = axes(fig, 'Units', 'centimeters', 'Position', [0.3 + (ci - 1) * 4.5, y0 + 2.75, 4.2, 3.1]); hold(ax, 'on');
        if ~isempty(I)
            hx = size(I, 2) / 2; hy = size(I, 1) / 2;
            image(ax, 'XData', (1:size(I, 2)) - hx, 'YData', hy - (1:size(I, 1)), 'CData', I);
        end
        plot(ax, real([pP; pP(1)]), imag([pP; pP(1)]), '-', 'Color', CT, 'LineWidth', 1.3);
        plot(ax, real([pS; pS(1)]), imag([pS; pS(1)]), '-', 'Color', CD, 'LineWidth', 1.3);
        zc = s.c(srow); rr = s.r(srow); t_ = linspace(0, 2 * pi, 80);
        fill(ax, real(zc + rr * exp(1i * t_)), imag(zc + rr * exp(1i * t_)), [1 0.2 0.2], 'FaceAlpha', 0.35, 'EdgeColor', [0.85 0 0], 'LineWidth', 1);
        ap = [pP; pS; zc + rr * [1; -1; 1i; -1i]]; xr = [min(real(ap)) max(real(ap))]; yr = [min(imag(ap)) max(imag(ap))];
        w = max(diff(xr), diff(yr) * 4.2 / 3.1) / 2 + 10; cx = mean(xr); cy = mean(yr);
        axis(ax, 'equal'); xlim(ax, cx + [-w w]); ylim(ax, cy + [-w w] * 3.1 / 4.2); axis(ax, 'off');
        plot(ax, cx - w + 8 + [0 2 * ppd], (cy - w * 3.1 / 4.2 + 8) * [1 1], 'w-', 'LineWidth', 2);
        if c >= 4, ttl = sprintf('%s (%.1f RF radii)', CLS2{c}, r_.e); else, ttl = sprintf('%s (%.0f%% on object)', CLS2{c}, 100 * r_.fA); end
        title(ax, ttl, 'FontSize', 6.5, 'FontWeight', 'normal');
        % traces of this site, this picture
        ax2 = axes(fig, 'Units', 'centimeters', 'Position', [0.9 + (ci - 1) * 4.5, y0 + 0.75, 3.5, 1.6]); hold(ax2, 'on');
        xT = squeeze(S.T(si, c, :))'; xD = squeeze(S.D(si, c, :))';
        patch(ax2, [200 500 500 200], [-10 -10 10 10], [0.93 0.93 0.93], 'EdgeColor', 'none');
        plot(ax2, R.tbin, xD, '-', 'Color', CD, 'LineWidth', 1); plot(ax2, R.tbin, xT, '-', 'Color', CT, 'LineWidth', 1);
        fmt(ax2); xlim(ax2, [-50 500]); v = [xT xD]; ylim(ax2, [min(v) max(v)] + [-0.05 0.05] * range(v));
        set(ax2, 'XTick', [0 200 400]); if ci == 1, ylabel(ax2, 'Response', 'FontSize', 6.5); end
        dm = mean(xT(LATE)) - mean(xD(LATE));
        text(ax2, 0.98, 0.95, sprintf('%d pictures, T%sD = %+.2f', S.n(si, c), char(8722), dm), 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 6);
    end
    annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [0.3 y0 + 6.3 18 0.4], 'EdgeColor', 'none', 'FontSize', 7, 'FontWeight', 'bold', 'String', ...
        sprintf('Example %s site (monkey %s, %s, ch %d): the same RF (red) in different pictures. Traces: this site, mean over all its pictures of that kind', AREAS{aa}, M, strrep(ds, '_', '\_'), S.ch(si)));
end
exportgraphics(fig, fullfile(FIG, 'rfs_examples.png'), 'Resolution', 250);
close(fig);
diary off

%% ===================================================================
function m = wpool(v, mk, w)
c = [];
for M = 1:2
    s = mk == M & isfinite(v) & w > 0;
    if nnz(s) >= 3, c(end + 1) = sum(w(s) .* v(s)) / sum(w(s)); end %#ok<AGROW>
end
m = mean(c); if isempty(c), m = NaN; end
end

function w = rsw(mk)
w = zeros(numel(mk), 1);
for M = 1:2
    s = find(mk == M); if isempty(s), continue; end
    w = w + accumarray(s(randi(numel(s), numel(s), 1)), 1, [numel(mk) 1]);
end
end

function R = add_hi(R, OUT, M, ds)
% channels 513-1024 live in the _hi response file
f = fullfile(OUT, sprintf('resp_%s_%s_hi.mat', M, ds));
if ~isfile(f), return; end
H = load(f, 'stimMean', 'chans'); assert(all(H.chans(:)' == 513:1024) && size(R.stimMean, 1) == 512);
R.stimMean = cat(1, R.stimMean, H.stimMean);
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
