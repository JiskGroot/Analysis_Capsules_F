%% sameobj_field.m
% Attentional field around the attended animal, on one example stimulus per
% pool (grey / city / jungle), V1 / V4 / IT, monkeys N + F.
%
% Value everywhere = late (200-500 ms) normMUA with the EXAMPLE TARGET animal
% attended - with the other animal attended (same picture, same site):
%   on the target animal   : RF on it              -> enhancement expected (+)
%   on the other animal    : RF on it              -> suppression expected (-)
%   on the background      : RF centre off both animals
% Observation = site x layout (layout = same picture with each animal as target).
%   On-object obs: sameobj_pool.m observations (V1/V4 'strict', IT 'dominant'),
%     located in the template frame of the animal under the RF.
%   Background obs: RF centre on neither animal; V1/V4: RF disc does not reach
%     the farther animal (may overlap the nearer one, so the border is covered);
%     IT: <= IT_MAXF of the disc on the farther animal. Located in the template
%     frame of the NEARER animal (outline distance from the RF centre);
%     m_near = nearer animal target - nearer animal distractor.
%   Each obs is drawn on the example in the pose of the animal whose frame it
%   lives in; sign + when that animal is the example target, - otherwise.
%   Background obs that land on an example animal are dropped.
% Sites: lines SNR (sameobj_pool: max over early/late x animal under the RF,
%   N > 0.7, F > 0.5), not noisy. Sites never on an animal have no lines SNR
%   and are therefore not included.
% Maps: Gaussian kernel per region (s.d. per area from the measured RF sizes, same
%   deg in every pool, sameobj_rf_kernel.m; KMODE 'fixed' = KERNEL template units),
%   painted only inside that region; N + F coverage-weighted; opacity from
%   MIN_W nearby observations.
%
% Output: results/dataset_pooling/sameobj/field/
%   field_<pool>_<SEL>.png/.pdf  rows V1/V4/IT; columns example | target +
%                                background | target + other animal | all regions
%   field_<pool>_<SEL>.mat       table F of all obs in the example frame (for transects)
%
% Inputs (workspace, optional): POOLS_RUN, SEL ('lines' | 'day5' | 'att' = attention p < 0.05, sameobj_att_sites.m), IT_MAXF, MARGIN,
%   MIN_TR (default 0): keep a picture pair only if BOTH attention conditions
%   have >= MIN_TR trials; outputs then get the suffix _tr<MIN_TR>
%   KMODE ('rf' default | 'fixed' = old kernel, no suffix), KFRAC (default 0.5 = half
%   the RF size, suffix _rfk50; 1 = full RF size, suffix _rfk)

if ~exist('POOLS_RUN', 'var'), POOLS_RUN = {'grey', 'city', 'jungle'}; end
if ~exist('SEL', 'var'), SEL = 'lines'; end
if ~exist('MIN_TR', 'var'), MIN_TR = 0; end
if ~exist('KMODE', 'var'), KMODE = 'rf'; end      % 'rf' = one s.d. per area from the RF sizes (sameobj_rf_kernel.m) | 'fixed' = KERNEL template units
if ~exist('KFRAC', 'var'), KFRAC = 0.5; end       % kernel s.d. = KFRAC x RF-size s.d. (KMODE 'rf'); suffix _rfk (1) or _rfk<100*KFRAC>
SFX = ''; if MIN_TR > 0, SFX = sprintf('_tr%d', MIN_TR); end
if strcmp(KMODE, 'rf'), SFX = [SFX '_rfk']; if KFRAC ~= 1, SFX = sprintf('%s%.0f', SFX, 100 * KFRAC); end, end
LOGP = ''; if numel(POOLS_RUN) == 1, LOGP = ['_' POOLS_RUN{1}]; end    % one log per pool when pools run in parallel
if ~exist('IT_MAXF', 'var'), IT_MAXF = 0.10; end
if ~exist('MARGIN', 'var'), MARGIN = 0.35; end      % crop margin around both animals (fraction of their extent)
MIN_W = 8; KERNEL = [15 15 25];
SNR_TH = struct('N', 0.7, 'F', 0.5);
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
CACHE = fullfile(OUT, 'sameobj', 'cache'); FIG = fullfile(OUT, 'sameobj', 'field');
if ~isfolder(FIG), mkdir(FIG); end
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
EXM = 'F'; HX = 512; HY = 384;
POOL.grey = {'comp_nat', 'nat_9pos4'};
POOL.city = {'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
POOL.jungle = {'comp_back100_jungle', 'comp_half_jungle'};
FOLDER = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}, ...
    {'comp_nat', '9pos_nat', 'comp_back100', 'comp_half', 'back_grid', 'back_grid_half_NEW'});
BKSEL = containers.Map({'comp_back100', 'comp_half', 'comp_back100_jungle', 'comp_half_jungle'}, {2, 2, 1, 1});
PPD.N = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}, ...
    {25.86, 22.85, 25.86, 28.93, 22.85, 25.62});
PPD.F = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}, ...
    {22.85, 22.85, 22.85, 22.85, 22.85, 25.62});
AREAS = {'V1', 'V4', 'IT'}; RGN = {'target', 'other animal', 'background'};
OBJC = [0.85 0.55 0.10; 0.20 0.55 0.85];
[gx, gy] = meshgrid(linspace(-1, 1, 9)); in_ = gx .^ 2 + gy .^ 2 <= 1; DISC = gx(in_) + 1i * gy(in_);
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
cm = load([B '_code' filesep 'cmap_3d.mat']); CMAPD = cm.cmap_3d;
diary(fullfile(FIG, sprintf('field_log_%s%s%s.txt', SEL, SFX, LOGP))); diary on
fprintf('\n==== sameobj_field %s  SEL %s  IT_MAXF %.2f ====\n', datestr(now), SEL, IT_MAXF);

RFK = sameobj_rf_kernel(CACHE); EXPPD = 22.85;               % examples of field pools are F bitmaps at 22.85 px/deg

for ip = 1:numel(POOLS_RUN)
    pool = POOLS_RUN{ip}; SETS = POOL.(pool); nK = numel(SETS);
    tag1 = SETS{1}; ex = pick_example(EXM, tag1, FOLDER(regexprep(tag1, '_jungle$', '')), BKSEL, OUT, CACHE, B, HX, HY, MARGIN);
    fprintf('%s: example %s z %d (geometry %d), IoU %.2f\n', pool, tag1, ex.z, ex.g, ex.iou);
    cT = ex.cP;                                       % example target class (fg 2: P animal on top = target)
    sz = size(ex.objMask{1});
    %% observations of all datasets, in template frames
    F = table(); if strcmp(SEL, 'att'), for M = 'NF', ATT.(M) = sameobj_att_sites(CACHE, SETS, M); end, end
    for k = 1:nK
        tag = SETS{k}; ds = regexprep(tag, '_jungle$', '');
        for M = 'NF'
            L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, tag)), 'Dk'); Dk = L_.Dk;
            R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim'); st = R.stim; TPL = Dk.TPL;
            s = Dk.site;
            switch SEL
                case 'lines', pass = s.snr >= SNR_TH.(M) & ~s.noisy;
                case 'day5',  pass = s.snrDay >= 5 & ~s.noisy;
                case 'att',   pass = ATT.(M).sig(s.ch) & ~s.noisy;
            end
            Lv = @(rw, g) Dk.L(sub2ind(size(Dk.L), rw, g)); Ev = @(rw, g) Dk.E(sub2ind(size(Dk.E), rw, g));
            % on-object observations
            ob = Dk.obs; trOK = Dk.cnt(ob.g2) >= MIN_TR & Dk.cnt(ob.g1) >= MIN_TR;
            r = find(pass(ob.site) & trOK); rw = s.row(ob.site(r));
            m = ob.sg(r) .* (Lv(rw, ob.g2(r)) - Lv(rw, ob.g1(r))); mE = ob.sg(r) .* (Ev(rw, ob.g2(r)) - Ev(rw, ob.g1(r)));
            g = ob.g2(r); isP = ob.sg(r) > 0; a_ = st.aS(g); a_(isP) = st.aP(g(isP));
            n = numel(r);
            F = [F; table(repmat(string(M), n, 1), repmat(k, n, 1), s.ch(ob.site(r)), s.area(ob.site(r)), ob.j(r), ob.cls(r), false(n, 1), ob.w(r), ...
                s.r(ob.site(r)) ./ abs(a_), m, mE, nan(n, 1), nan(n, 1), 'VariableNames', ...
                {'M', 'k', 'ch', 'area', 'lay', 'cls', 'bg', 'w', 'rho', 'm', 'mE', 'dNear', 'dFar'})]; %#ok<AGROW>
            % background observations
            key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
            i2 = find(st.fg == 2 & Dk.cnt > 0); i1 = find(st.fg == 1 & Dk.cnt > 0);
            [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
            keep = find(pass); sc = s.c(keep); sr = s.r(keep); sa = s.area(keep); Dp = sc + sr .* DISC.';
            rows = cell(size(pairs, 1), 1); ppd = PPD.(M)(ds);
            for j = 1:size(pairs, 1)
                g2 = pairs(j, 1); g1 = pairs(j, 2); cP = st.cls(g2); cS = 3 - cP;
                if Dk.cnt(g2) < MIN_TR || Dk.cnt(g1) < MIN_TR, continue; end
                pP = st.aP(g2) * TPL(cP).w + st.bP(g2);
                if st.refl(g2), pS = st.aS(g2) * conj(TPL(cS).w) + st.bS(g2); else, pS = st.aS(g2) * TPL(cS).w + st.bS(g2); end
                cOn = inpolygon(real(sc), imag(sc), real(pP), imag(pP)) | inpolygon(real(sc), imag(sc), real(pS), imag(pS));
                c0 = find(~cOn); if isempty(c0), continue; end
                dP = pdist_poly(sc(c0), pP); dS = pdist_poly(sc(c0), pS); nearP = dP <= dS;
                P_ = Dp(c0, :);
                fP = mean(reshape(inpolygon(real(P_(:)), imag(P_(:)), real(pP), imag(pP)), size(P_)), 2);
                fS = mean(reshape(inpolygon(real(P_(:)), imag(P_(:)), real(pS), imag(pS)), size(P_)), 2);
                fFar = fS; fFar(~nearP) = fP(~nearP);
                isIT = sa(c0) == 3;
                ok = (~isIT & fFar == 0) | (isIT & fFar <= IT_MAXF);
                c0 = c0(ok); nearP = nearP(ok); dn = min(dP(ok), dS(ok)); df = max(dP(ok), dS(ok));
                if isempty(c0), continue; end
                rw = s.row(keep(c0));
                mP = Lv(rw, g2 * ones(numel(c0), 1)) - Lv(rw, g1 * ones(numel(c0), 1));
                eP = Ev(rw, g2 * ones(numel(c0), 1)) - Ev(rw, g1 * ones(numel(c0), 1));
                sg = 2 * nearP - 1;
                aN = st.aS(g2) * ones(numel(c0), 1); bN = st.bS(g2) * ones(numel(c0), 1); aN(nearP) = st.aP(g2); bN(nearP) = st.bP(g2);
                w = (sc(c0) - bN) ./ aN; rf = ~nearP & st.refl(g2); w(rf) = conj(w(rf));
                cl = cS * ones(numel(c0), 1); cl(nearP) = cP;
                n = numel(c0);
                rows{j} = table(repmat(string(M), n, 1), repmat(k, n, 1), s.ch(keep(c0)), sa(c0), j * ones(n, 1), cl, true(n, 1), w, ...
                    sr(c0) ./ abs(aN), sg .* mP, sg .* eP, dn / ppd, df / ppd, 'VariableNames', ...
                    {'M', 'k', 'ch', 'area', 'lay', 'cls', 'bg', 'w', 'rho', 'm', 'mE', 'dNear', 'dFar'});
            end
            F = [F; vertcat(rows{:})]; %#ok<AGROW>
        end
    end
    %% into the example frame
    pE = complex(nan(height(F), 1));
    for cl = 1:2
        q = F.cls == cl; pE(q) = ex.A(cl) * transform(F.w(q), ex.refl(cl)) + ex.Bp(cl);
    end
    F.x = real(pE) - ex.x0; F.y = ex.y0 - imag(pE);          % crop pixel coordinates
    F.v = F.m .* (1 - 2 * (F.cls ~= cT)); F.vE = F.mE .* (1 - 2 * (F.cls ~= cT));
    F.rgn = 3 * ones(height(F), 1); F.rgn(~F.bg & F.cls == cT) = 1; F.rgn(~F.bg & F.cls ~= cT) = 2;
    xi = round(F.x); yi = round(F.y); inC = xi >= 1 & xi <= sz(2) & yi >= 1 & yi <= sz(1);
    onEx = false(height(F), 1); ii = sub2ind(sz, yi(inC), xi(inC));
    onEx(inC) = ex.objMask{1}(ii) | ex.objMask{2}(ii);
    F.dropped = F.bg & onEx;                                   % background obs landing on an example animal
    F.inCrop = inC;
    fprintf('%s: obs per region (target / other / background; dropped bg %d, outside crop %d)\n', pool, sum(F.dropped), sum(~inC));
    for a = 1:3
        for M = 'NF'
            q = F.area == a & F.M == M & ~F.dropped;
            fprintf('  %s %s: obs %s, sites %s\n', AREAS{a}, M, mat2str(accumarray(F.rgn(q), 1, [3 1])'), ...
                mat2str(arrayfun(@(r) numel(unique(F.ch(q & F.rgn == r))), 1:3)));
        end
    end
    %% maps per area and region
    regMask = {ex.objMask{cT}, ex.objMask{3 - cT}, ~(ex.objMask{1} | ex.objMask{2})};
    MAPS = cell(1, 3); CL = zeros(1, 3);
    if strcmp(KMODE, 'rf'), SDPX = KFRAC * RFK.sd * EXPPD; else, SDPX = KERNEL * mean(abs(ex.A)); end
    fprintf('%s: kernel s.d. (%s) %s deg (V1/V4/IT)\n', pool, KMODE, mat2str(SDPX / EXPPD, 3));
    for a = 1:3
        sd = SDPX(a);
        mp = struct('v', zeros(sz), 'w', zeros(sz));
        mon = struct();
        for M = 'NF'
            Vm = zeros(sz); Wm = zeros(sz);
            for rg = 1:3
                q = F.area == a & F.M == M & F.rgn == rg & ~F.dropped;
                [m_, w_] = kernel_px(F.x(q), F.y(q), F.v(q), sd, sz);
                Vm(regMask{rg}) = m_(regMask{rg}); Wm(regMask{rg}) = w_(regMask{rg});
            end
            mon.(M) = Vm; mon.(['w' M]) = min(1, Wm / MIN_W);
        end
        mp.v = (mon.wN .* mon.N + mon.wF .* mon.F) ./ max(mon.wN + mon.wF, eps); mp.w = max(mon.wN, mon.wF);
        MAPS{a} = mp;
        CL(a) = prctile(abs(mp.v(mp.w > 0.5)), 95);
        % site means per region (N+F = mean of monkeys)
        e = nan(2, 3);
        for im = 1:2
            M = 'NF'; M = M(im);
            for rg = 1:3
                q = F.area == a & F.M == M & F.rgn == rg & ~F.dropped & F.inCrop;
                if ~any(q), continue; end
                [~, ~, j_] = unique(F.ch(q)); e(im, rg) = mean(accumarray(j_, F.v(q)) ./ accumarray(j_, 1));
            end
        end
        fprintf('%s %s site means (example-target sign) target / other / background: N %s  F %s  N+F %s\n', pool, AREAS{a}, ...
            sprintf('%+.3f ', e(1, :)), sprintf('%+.3f ', e(2, :)), sprintf('%+.3f ', mean(e, 1, 'omitnan')));
    end
    CL = max(0.04, 0.02 * ceil(CL / 0.02));
    %% figure: rows areas, columns example | target + background | target + other | all
    cw = 5.2; rh = cw * sz(1) / sz(2) + 0.5; top = 1.3; W = 4 * cw + 1.1; H = 3 * rh + top + 1.6;
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 W H], 'Visible', 'off', 'DefaultAxesFontSize', 6.5);
    COLT = {'Example stimulus', 'Target + background', 'Target + other animal', 'All regions'};
    SHOW = {[], [1 3], [1 2], [1 2 3]};
    for a = 1:3
        y0 = H - top - a * rh + 0.2;
        for c = 1:4
            ax = axes(fig, 'Units', 'centimeters', 'Position', [0.8 + (c - 1) * cw, y0, cw - 0.2, rh - 0.5]);
            if c == 1
                image(ax, ex.img); hold(ax, 'on'); outl(ax, ex, OBJC, cT); draw_cues(ax, ex, true);
                axis(ax, 'image'); set(ax, 'XTick', [], 'YTick', [], 'XColor', [.7 .7 .7], 'YColor', [.7 .7 .7]);
                ylabel(ax, AREAS{a}, 'FontWeight', 'bold', 'FontSize', 9, 'Color', 'k');
            else
                msk = false(sz); for rg = SHOW{c}, msk = msk | regMask{rg}; end
                show_field(ax, ex, MAPS{a}.v, MAPS{a}.w .* msk, OBJC, CMAPD, CL(a), cT);
            end
            if a == 1, title(ax, COLT{c}, 'FontWeight', 'normal', 'FontSize', 8); end
        end
        ax = axes(fig, 'Units', 'centimeters', 'Position', [W - 0.3 - cw + 0.6, y0 - 0.32, cw - 1.6, 0.14]);
        nc = size(CMAPD, 1); image(ax, permute(CMAPD, [3 1 2]));
        set(ax, 'XTick', [1 (nc + 1) / 2 nc], 'XTickLabel', {sprintf('%.2f', -CL(a)), '0', sprintf('+%.2f', CL(a))}, ...
            'YTick', [], 'FontSize', 5.5, 'TickLength', [0 0]);
    end
    PT = struct('grey', 'Grey background', 'city', 'City background', 'jungle', 'Jungle background');
    if strcmp(SEL, 'lines'), stx = 'lines SNR (N > 0.7, F > 0.5)'; elseif strcmp(SEL, 'att'), stx = 'with attention effect (p < 0.05)'; else, stx = 'SNR_{day} \geq 5'; end
    annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [0.3 H - 1.0 W - 0.6 0.9], 'String', ...
        sprintf('%s: late attentional field (200-500 ms), %s target attended - other animal attended', PT.(pool), ...
        lower(char(ex.clsName))), 'EdgeColor', 'none', 'FontSize', 9.5, 'FontWeight', 'bold');
    ax = axes(fig, 'Units', 'centimeters', 'Position', [0.3 0.05 W - 0.6 0.9], 'Visible', 'off');
    text(ax, 0, 0.5, {sprintf('normMUA, monkeys N + F (coverage-weighted), sites %s; all datasets of the pool (%s) in the template frame of the animal under / nearest the RF.', stx, strjoin(strrep(SETS, '_', '\_'), ', ')), ...
        'Green = enhancement (target attended > other attended), purple = suppression. Thick outline = target. Green dot = start point, red dots = end points.'}, ...
        'FontSize', 6, 'Interpreter', 'tex', 'Color', [.25 .25 .25], 'VerticalAlignment', 'middle');
    exportgraphics(fig, fullfile(FIG, sprintf('field_%s_%s%s.png', pool, SEL, SFX)), 'Resolution', 250);
    exportgraphics(fig, fullfile(FIG, sprintf('field_%s_%s%s.pdf', pool, SEL, SFX)), 'ContentType', 'vector');
    close(fig);
    save(fullfile(FIG, sprintf('field_%s_%s%s.mat', pool, SEL, SFX)), 'F', 'ex', 'MAPS', 'CL', 'SETS', 'SEL', 'KERNEL', 'KMODE', 'KFRAC', 'SDPX', 'MIN_W', 'IT_MAXF', 'MIN_TR', '-v7.3');
end
diary off

%% ===================================================================
function d = pdist_poly(p, poly)
a = poly(:); b = a([2:end 1]); ab = b - a; L2 = abs(ab) .^ 2; L2(L2 == 0) = eps;
d = inf(numel(p), 1);
for s = 1:numel(a)
    t = real((p - a(s)) .* conj(ab(s))) / L2(s); t = min(max(t, 0), 1);
    d = min(d, abs(p - (a(s) + t * ab(s))));
end
end

function z = transform(w, refl)
z = w; if refl, z = conj(w); end
end

function [Mp, Wt] = kernel_px(x, y, v, sd, sz)
h = ceil(3 * sd); szp = sz + 2 * h;
ci = round(x) + h; ri = round(y) + h;
ok = ci >= 1 & ci <= szp(2) & ri >= 1 & ri <= szp(1) & isfinite(v);
A = accumarray([ri(ok) ci(ok)], v(ok), szp); Nn = accumarray([ri(ok) ci(ok)], 1, szp);
k = exp(-0.5 * ((-h:h) / sd) .^ 2);
bl = @(X) conv2(conv2(X, k, 'same'), k', 'same');
Wt = bl(Nn); Mp = bl(A) ./ max(Wt, eps);
Wt = Wt(h + (1:sz(1)), h + (1:sz(2))); Mp = Mp(h + (1:sz(1)), h + (1:sz(2)));
end

function outl(ax, ex, OBJC, cT)
for c = 1:2
    p = ex.poly{c};
    plot(ax, real(p([1:end 1])) - ex.x0, ex.y0 - imag(p([1:end 1])), '-', 'Color', OBJC(c, :), 'LineWidth', 0.5 + 0.8 * (c == cT));
end
end

function show_field(ax, ex, Mp, al, OBJC, cmap, cl, cT)
g = mean(double(ex.img), 3) / 255; g = 0.55 + 0.45 * g;
rgb = repmat(g, 1, 1, 3);
C = ind2rgb(round(rescale(Mp, 1, size(cmap, 1), 'InputMin', -cl, 'InputMax', cl)), cmap);
al = 0.92 * al;
rgb = (1 - al) .* rgb + al .* C;
image(ax, rgb); hold(ax, 'on');
outl(ax, ex, OBJC, cT); draw_cues(ax, ex, false);
axis(ax, 'image'); set(ax, 'XTick', [], 'YTick', [], 'Box', 'on', 'XColor', [.7 .7 .7], 'YColor', [.7 .7 .7]);
end

function draw_cues(ax, ex, full)
if ex.tgtP, zT = ex.tEnd(1); zD = ex.tEnd(2); else, zT = ex.tEnd(2); zD = ex.tEnd(1); end
X = real([ex.cue zT zD]) - ex.x0; Y = ex.y0 - imag([ex.cue zT zD]);
if full
    plot(ax, X(2:3), Y(2:3), 'o', 'MarkerSize', 3.4, 'MarkerFaceColor', [0.85 0.1 0.1], 'MarkerEdgeColor', 'k', 'LineWidth', 0.3);
    plot(ax, X(1), Y(1), 'o', 'MarkerSize', 3.8, 'MarkerFaceColor', [0.1 0.75 0.2], 'MarkerEdgeColor', 'k', 'LineWidth', 0.4);
else
    plot(ax, X(2:3), Y(2:3), 'o', 'MarkerSize', 2.4, 'MarkerFaceColor', 'none', 'MarkerEdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.35);
    plot(ax, X(1), Y(1), 'o', 'MarkerSize', 2.4, 'MarkerFaceColor', [0.2 0.2 0.2], 'MarkerEdgeColor', 'none');
end
end

function ex = pick_example(M, tag, folder, BKSEL, OUT, CACHE, B, HX, HY, MARGIN)
% as sameobj_coverage.m, with a wider crop (MARGIN) so the background is visible
ds = regexprep(tag, '_jungle$', '');
C = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, ds)), 'T', 'info');
R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'trialStim');
T = C.T; st = R.stim; TPL = C.info.TPL;
keep = true(height(T), 1);
if isKey(BKSEL, tag)
    L_ = load(fullfile(CACHE, sprintf('bk_%s_%s.mat', M, ds)), 'AL8'); keep = L_.AL8(T.trial) == BKSEL(tag);
end
sd = [B '_stims' filesep 'monkey' M filesep folder filesep];
g = R.trialStim(keep); zz = T.z(keep);
cand = unique(g(st.fg(g) == 2));
nT = accumarray(g, 1, [height(st) 1]);
[~, o] = sortrows([double(st.cc(cand) ~= 1), -nT(cand)]); cand = cand(o);
zs = unique(zz); zs = zs(round(linspace(1, numel(zs), min(15, numel(zs)))));
S = [];
for z = zs(:)'
    f = sprintf('%s%03d.bmp', sd, z); if ~isfile(f), continue; end
    I = imread(f); if size(I, 3) == 1, I = repmat(I, 1, 1, 3); end
    S = cat(4, S, I);
end
bg = median(double(S), 4);
best = struct('iou', -1, 'sc', -1);
for q = 1:min(40, numel(cand))
    gi = cand(q);
    z = mode(zz(g == gi));
    f = sprintf('%s%03d.bmp', sd, z); if ~isfile(f), continue; end
    I = imread(f); if size(I, 3) == 1, I = repmat(I, 1, 1, 3); end
    obj = max(abs(double(I) - bg), [], 3) > 25;
    [pP, pS] = polys(st, gi, TPL);
    mk = poly2mask(real(pP) + HX, HY - imag(pP), size(I, 1), size(I, 2)) | poly2mask(real(pS) + HX, HY - imag(pS), size(I, 1), size(I, 2));
    iou = sum(mk(:) & obj(:)) / sum(mk(:) | obj(:));
    sc = iou + 0.15 * (st.cc(gi) == 1);
    if sc > best.sc, best = struct('iou', iou, 'sc', sc, 'g', gi, 'z', z, 'I', I, 'pP', pP, 'pS', pS); end
    if iou > 0.9 && st.cc(gi) == 1, break; end
end
gi = best.g; cP = st.cls(gi); cS = 3 - cP;
allp = [best.pP(:); best.pS(:)];
xr = [min(real(allp)) max(real(allp))]; yr = [min(imag(allp)) max(imag(allp))];
m = MARGIN * max(diff(xr), diff(yr));
x0 = floor(xr(1) - m); x1 = ceil(xr(2) + m); y1 = ceil(yr(2) + m); y0b = floor(yr(1) - m);
cols = max(1, x0 + HX):min(size(best.I, 2), x1 + HX); rows = max(1, HY - y1):min(size(best.I, 1), HY - y0b);
ex.img = best.I(rows, cols, :);
ex.x0 = cols(1) - 1 - HX; ex.y0 = HY - rows(1) + 1;
ex.z = best.z; ex.g = gi; ex.iou = best.iou; ex.cP = cP;
CN = {'Crocodile', 'Monkey'}; ex.clsName = CN{cP};
ex.A = zeros(1, 2); ex.Bp = zeros(1, 2); ex.refl = false(1, 2); ex.poly = cell(1, 2);
ex.A(cP) = st.aP(gi); ex.Bp(cP) = st.bP(gi); ex.poly{cP} = best.pP;
ex.A(cS) = st.aS(gi); ex.Bp(cS) = st.bS(gi); ex.refl(cS) = st.refl(gi); ex.poly{cS} = best.pS;
ex.cue = st.aP(gi) * TPL(cP).cue(st.cc(gi)) + st.bP(gi);
ex.cueAll = zeros(2, 2);
for cl = 1:2, ex.cueAll(cl, :) = ex.A(cl) * transform(TPL(cl).cue(:).', ex.refl(cl)) + ex.Bp(cl); end
ex.tEnd = [ex.cueAll(cP, 3 - st.cc(gi)), ex.cueAll(cS, 2)];
ex.tgtP = st.fg(gi) == 2;
[ny, nx, ~] = size(ex.img); ex.objMask = cell(1, 2);
for cl = 1:2
    p = ex.poly{cl};
    ex.objMask{cl} = poly2mask(real(p) - ex.x0 + 0.5, ex.y0 - imag(p) + 0.5, ny, nx);
end
ex.objMask{cS} = ex.objMask{cS} & ~ex.objMask{cP};
ex.ppd = 22.85;                                                   % F 2024 example bitmaps
end

function [pP, pS] = polys(st, gi, TPL)
cP = st.cls(gi); cS = 3 - cP;
pP = st.aP(gi) * TPL(cP).w + st.bP(gi);
if st.refl(gi), pS = st.aS(gi) * conj(TPL(cS).w) + st.bS(gi); else, pS = st.aS(gi) * TPL(cS).w + st.bS(gi); end
end
