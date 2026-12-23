%% nat_xsection.m
% Attentional modulation as a function of where the RF lies relative to the two
% animals (2026-11-24). Natural animals on grey (comp_nat) and on natural scenes
% (comp_back100; city and jungle pictures kept apart, so both conditions of a
% pair always show the identical image). In these sets the crocodile and the
% monkey are shown at an angle to each other (median ~60 deg between long axes).
%
% For every RF x picture pair:
%   T - D = response with the CROCODILE as target - response to the same picture
%           with the MONKEY as target (T is always the crocodile)
%   dC, dM = signed distance from the RF centre to the closest point of the
%            crocodile / monkey outline (deg; < 0 inside)
% Cross-section: each point is placed relative to the animal it is nearer to:
%   left  part: aligned to the target (crocodile): x = dC  (inside -> edge -> background)
%   right part: aligned to the distractor (monkey): x = dM  (background -> edge -> inside)
% RF classes (T = crocodile, D = monkey; user's sketch 2026-11-24): on T, on D; BETWEEN = background
% inside the convex hull of both animals that can see the other animal (the space in the angle);
% OUTER = background outside the hull, except beyond a gap edge (hull edge spanning empty space from
% one animal to the other = open side of the angle); outer next to T is used, outer next to D is
% reported only. Outer is kept up to the distance from the edge that between RFs reach (95th
% percentile per area). Pockets of one animal's own outline and RFs beyond gap edges are not used.
% Every RF contributes all its picture pairs; near and on the animals there are
% more points than in the background between them.
% Monkey N (Nilson) only for now. Activity = late window (200-500 ms).
% Normalisation: within an RF, all projections in a bin are averaged (one value
% per RF per bin; responses are normalised MUA per channel). Across RFs: mean,
% expressed as % of the same quantity for RFs lying entirely on the crocodile
% (IT: RF centre on the crocodile), recomputed in every bootstrap sample.
% 95% CI: 1,000 bootstrap samples of RFs. A bin is shown when >= 15 RFs contribute.
% Sites (max-SNR rule): SNR = (window mean - baseline mean) / baseline SD over trials,
% for the early (40-100 ms) and late (200-500 ms) window with the crocodile and with
% the monkey as target; a site is used when the largest of the four is >= 0.7.
% Run per monkey (workspace MONK = 'N' default, or 'F'; max-SNR threshold N 0.7, F 0.5).
% SEL (workspace): 'max' (default) = the max-SNR rule above; 'day5' (2026-12-23) = SNR_day >= 5 in that data set
% (normMUA SNR, minimum over recording days; the main rule of sameobj_pool.m) for ALL units, also units never on an
% animal; outputs get the suffix _day5. MIN_TR (default 0) = min trials per condition per picture (suffix _tr<n>).
% Uses bg_extent.m caches built with SNR_TH = -inf, TAG = '_all<M>', MONKEYS = '<M>'.
% Output: results/dataset_pooling/gap/nat_xsection/xs_nat.pdf/.png, xs_nat_stats.txt

NB = 1000; rng(1);
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
CACHE = fullfile(OUT, 'sameobj', 'cache'); RD = fullfile(OUT, 'gap', 'bg_extent');
FIG = fullfile(OUT, 'gap', 'nat_xsection'); if ~isfolder(FIG), mkdir(FIG); end
if ~exist('POOL', 'var')                                       % data sets per background (animals at an angle)
    POOL = {{'comp_nat'}, {'comp_back100'}};                      % default: comp sets only. nat_9pos4 and the grid sets
end                                                              % can be added, but their outer RFs carry large 40-100 ms
                                                                 % T - D of unknown origin (checked 2026-11-24)
DS = cellfun(@(c) strjoin(c, '+'), POOL, 'UniformOutput', false); PNL = {'Grey background', 'Natural scene'}; AREAS = {'V1', 'V4', 'IT'};
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62]; CZ = [0.80 0.80 0.80]; CE = [0.50 0.50 0.50]; CK = [0.15 0.15 0.15];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');

%% ---------------- data: keep the crocodile-target row of every RF x pair ----------------
if ~exist('MONK', 'var'), MONK = 'N'; end                 % one monkey per run: 'N' (Nilson) or 'F' (Figaro)
SNRMIN = struct('N', 0.7, 'F', 0.5); SNRMIN = SNRMIN.(MONK);   % max-SNR threshold per monkey
SFX = ''; if MONK == 'F', SFX = '_F'; end                   % output suffix (Nilson keeps the original names)
if ~exist('RAW', 'var'), RAW = false; end                     % true: T - D in normMUA (no division by the on-T value)
if ~exist('CENTRE', 'var'), CENTRE = MONK == 'F'; end          % true: background classes by RF centre in all areas
if CENTRE && MONK ~= 'F', SFX = [SFX '_centre']; end           % Nilson centre-rule outputs get their own names
if any(cellfun(@numel, POOL) > 1), SFX = [SFX '_pool']; end   % pooled data sets get their own names
if ~exist('SEL', 'var'), SEL = 'max'; end; assert(ismember(SEL, {'max', 'day5'}));
if ~exist('MIN_TR', 'var'), MIN_TR = 0; end
if strcmp(SEL, 'day5'), SFX = [SFX '_day5']; end
if MIN_TR > 0, SFX = sprintf('%s_tr%d', SFX, MIN_TR); end
OSFX = SFX; if RAW, OSFX = [SFX '_raw']; end
if RAW, NF = '%+8.4f'; UN = ''; else, NF = '%6.1f'; UN = '%%'; end
PPDM = struct('N', 25.86, 'F', 22.85);
X = cell(2, 1); GEO = cell(1, 2);
for k = 1:2
    Yk = cell(0, 1);
    for ds_ = POOL{k}
    DSk = ds_{1};
    L_ = load(fullfile(RD, sprintf('bge_obs_%s_all%s.mat', DSk, MONK)), 'X'); Y = L_.X;   % all non-noisy sites (bg_extent.m, TAG _all<M>)
    Y = Y(Y.M == string(MONK), :);
    keepRow = false(height(Y), 1);
    for M = MONK
        R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, DSk)), 'stim'); st = R.stim;
        key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
        i2 = find(st.fg == 2); i1 = find(st.fg == 1);
        [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];   % same pairing as bg_extent.m
        crocA = 1 + (st.cls(pairs(:, 1)) ~= 1);           % A = 1 when the P animal (target in fg 2) is the crocodile (class 1)
        m = Y.M == M; keepRow(m) = Y.A(m) == crocA(Y.pic(m));
        GEO{M == 'NF'} = struct('st', st, 'pairs', pairs); %#ok<SAGROW>
    end
    Y = Y(keepRow, :);
    % per row: lines SNR, line of sight to the farther animal, and the early visual response
    Y.msnr = nan(height(Y), 1); Y.facing = false(height(Y), 1); Y.inHull = false(height(Y), 1); Y.outerOK = false(height(Y), 1);
    for M = MONK
        L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, DSk)), 'Dk'); s_ = L_.Dk.site; TPL = L_.Dk.TPL;
        th = -inf;                                              % the _allN cache keeps every non-noisy site
        keep = find(s_.snr >= th & ~s_.noisy); G_ = GEO{M == 'NF'};
        rm = find(Y.M == M);
        % max-SNR rule: SNR = (window mean - baseline mean) / baseline SD over trials, for the early (40-100 ms)
        % and late (200-500 ms) window, with the crocodile and with the monkey as target; site kept if the max >= 0.7
        R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, DSk)), 'trialStim', 'Wearly', 'Wlate', 'Wbase'); ts = R.trialStim;
        We = double(R.Wearly); Wl = double(R.Wlate); Wb = double(R.Wbase);
        fh = fullfile(OUT, sprintf('resp_%s_%s_hi.mat', M, DSk));
        if isfile(fh), H = load(fh, 'Wearly', 'Wlate', 'Wbase'); We = [We; double(H.Wearly)]; Wl = [Wl; double(H.Wlate)]; Wb = [Wb; double(H.Wbase)]; end %#ok<AGROW>
        stt = G_.st; crocT = (stt.fg(ts) == 2 & stt.cls(ts) == 1) | (stt.fg(ts) == 1 & stt.cls(ts) == 2);
        sn = -inf(size(We, 1), 1);
        for c = {crocT, ~crocT}
            t = c{1}; bm = mean(Wb(:, t), 2); bs = std(Wb(:, t), 0, 2);
            sn = max([sn, (mean(We(:, t), 2) - bm) ./ bs, (mean(Wl(:, t), 2) - bm) ./ bs], [], 2);
        end
        Y.msnr(rm) = sn(Y.ch(rm));
        sk_ = keep(Y.site(rm)); assert(isequal(s_.ch(sk_), Y.ch(rm)) && isequal(s_.area(sk_), Y.area(rm)), 'site index does not match the cache');
        Y.snrDay = nan(height(Y), 1); Y.snrDay(rm) = s_.snrDay(sk_);
        for j = unique(Y.pic(rm))'
            r_ = rm(Y.pic(rm) == j); z = s_.c(keep(Y.site(r_)));
            [pP, pS] = polys(G_.st, G_.pairs(j, 1), TPL);
            if G_.st.cls(G_.pairs(j, 1)) == 1, pC = pP; pM = pS; else, pC = pS; pM = pP; end
            [~, fac, inH, oOK] = between_rule(z, pC, pM);
            Y.facing(r_) = fac; Y.inHull(r_) = inH; Y.outerOK(r_) = oOK;
        end
    end
    for v_ = {'dT', 'dD', 'fT', 'fD', 'late', 'lateSw', 'early', 'earlySw', 'r'}, Y.(v_{1}) = double(Y.(v_{1})); end
    Y.v = Y.late - Y.lateSw; Y.vE = Y.early - Y.earlySw;       % crocodile target - monkey target
    Y.dC = Y.dT; Y.dM = Y.dD;
    Y.onC = Y.fT == 1 & Y.fD == 0;
    Y.between = Y.dC >= 0 & Y.dM >= 0 & Y.facing & Y.inHull;
    % RF classes (T = crocodile): 1 outer background of T (nearer T, not between), 2 on T, 3 between, 4 on D.
    % Background classes (1, 3): V1 and V4 only when the whole RF disc touches neither animal; IT by the
    % RF centre alone (IT RFs are larger than the gaps, so IT background RFs still partly cover the animals).
    clearDisc = (Y.fT == 0 & Y.fD == 0) | Y.area == 3 | CENTRE;   % CENTRE (default for Figaro): RF centre rule in all areas
    Y.cls = zeros(height(Y), 1);
    % outer: background outside the joint hull and not beyond a gap edge (open side of the angle); class 1 next
    % to T, class 5 next to D (reported only). Distance cutoff: outer is kept only up to the distance from the
    % animal's edge that between RFs reach (95th percentile per area), see below.
    bgOut = Y.dC >= 0 & Y.dM >= 0 & Y.outerOK & clearDisc;
    Y.cls(bgOut & Y.dC < Y.dM) = 1; Y.cls(bgOut & Y.dM <= Y.dC) = 5;
    Y.cls(Y.dC < 0) = 2; Y.cls(Y.between & clearDisc) = 3; Y.cls(Y.dM < 0) = 4;
    Y.s = Y.dC ./ (Y.dC + Y.dM);                                 % relative position between the animals (0 = T edge, 1 = D edge)
    Y.key = Y.M + "_" + string(Y.ch); Y.mk = 1 + (Y.M == "F");
    % sites: units whose RF centre lands on an animal in any picture must pass the max-SNR rule (>= 0.7);
    % units that never land on an animal are kept (their RFs only ever see background)
    [uk, ~, rid] = unique(Y.key);
    lands = accumarray(rid, double(Y.dC < 0 | Y.dM < 0), [numel(uk) 1], @max) > 0;
    snrOK = accumarray(rid, Y.msnr, [numel(uk) 1], @max) >= SNRMIN;
    okS = snrOK | ~lands;
    if strcmp(SEL, 'day5')
        okD = accumarray(rid, Y.snrDay, [numel(uk) 1], @min) >= 5; ar_ = accumarray(rid, Y.area, [numel(uk) 1], @max);
        for a_ = 1:3, u_ = ar_ == a_; fprintf('   DAY5 %s %-20s %s: %d non-noisy units, old rule %d, SNR_day >= 5 %d, both %d\n', MONK, DSk, AREAS{a_}, nnz(u_), nnz(okS & u_), nnz(okD & u_), nnz(okS & okD & u_)); end
        okS = okD;
    end
    fprintf(['%s %s: %d non-noisy sites; %d land on an animal (%d of them max-SNR >= %.1f); %d never land on an animal; used %d' newline], ...
        MONK, DSk, numel(uk), nnz(lands), nnz(lands & snrOK), SNRMIN, nnz(~lands), nnz(okS));
    Y = Y(okS(rid) & Y.nTr >= MIN_TR, :);
    Yk{end + 1, 1} = Y; %#ok<SAGROW>
    end
    Y = vertcat(Yk{:});
    for a_ = 1:3
        b_ = Y.area == a_ & Y.cls == 3; if ~any(b_), continue; end
        cutT = prctile(Y.dC(b_), 95); cutD = prctile(Y.dM(b_), 95);
        Y.cls(Y.area == a_ & Y.cls == 1 & Y.dC > cutT) = 0; Y.cls(Y.area == a_ & Y.cls == 5 & Y.dM > cutD) = 0;
        fprintf('%s area %d: outer cutoff (95th pct of between distance) %.2f deg from T edge, %.2f deg from D edge\n', DS{k}, a_, cutT, cutD);
    end
    X{k} = Y;
end

save(fullfile(FIG, ['xs_obs' SFX '.mat']), 'X', 'DS', 'AREAS', '-v7.3');      % classified observations (used by xs_peak.m)

%% ---------------- profiles ----------------
CY = [0.96 0.78 0.10]; CR = [0.84 0.16 0.16]; CO = [0.96 0.52 0.10]; CB = [0.17 0.47 0.82];   % outer, on T, between, on D
CLS = {'outer side of T', 'on T', 'between T and D', 'on D'}; CC = [CY; CR; CO; CB]; CTD = [CT; CD];
XY = [3 4.5 6]; BWy = [0.25 0.5 0.75]; BWd = [0.25 0.375 0.5]; BWs = [0.1 0.125 0.2]; DMAX = 1.5;
fid = fopen(fullfile(FIG, ['xs_nat_stats' OSFX '.txt']), 'w');
fprintf(fid, ['nat_xsection, monkey ' MONK ': T - D = crocodile target - monkey target (same picture), late 200-500 ms.\n']);
if RAW, fprintf(fid, 'Values in normMUA (raw units, not %% of on-T).\n'); end
if strcmp(SEL, 'day5'), fprintf(fid, 'UNIT RULE: SNR_day >= 5 per data set, all units (the max-SNR text below does not apply).\n'); end
fprintf(fid, 'Units landing on an animal: max-SNR >= %.1f; units never on an animal: all. RF mean per bin -> mean over RFs; 95%% CI bootstrap over RFs (%d).\n', SNRMIN, NB);
P = cell(2, 3);
for k = 1:2
    for a = 1:3
        Y = X{k}(X{k}.area == a, :);
        [uk, ~, rid] = unique(Y.key); nR = numel(uk); rmk = accumarray(rid, Y.mk, [nR 1], @max);
        Wb = bootw(rmk, NB);
        nOn = accumarray(rmk(unique(rid(Y.onC))), 1, [2 1]);
        if all(nOn(unique(rmk)) >= 15), rs = Y.onC; refLbl = 'RF on T'; else, rs = Y.cls == 2; refLbl = 'RF centre on T'; end
        ref = accumarray(rid(rs), Y.v(rs), [nR 1], @mean, NaN); [refm, refb] = wmeanb(ref, rmk, Wb);
        refRaw = refm; if RAW, refm = 100; refb = 100 * ones(size(refb)); end   % raw: values stay in normMUA
        args = {Y, rid, rmk, Wb, refm, refb};
        Sg = cell(1, 4);
        Sg{1} = prof(args{:}, Y.cls == 1, Y.dC, 0:BWy(a):XY(a));
        Sg{2} = prof(args{:}, Y.cls == 2, -Y.dC, 0:BWd(a):DMAX);
        Sg{3} = prof(args{:}, Y.cls == 3, Y.s, 0:BWs(a):1);
        Sg{4} = prof(args{:}, Y.cls == 4, -Y.dM, 0:BWd(a):DMAX);
        Cmp = {Sg{1}, prof(args{:}, Y.cls == 3, Y.dC, 0:BWy(a):XY(a))};
        P{k, a} = struct('Sg', {Sg}, 'Cmp', {Cmp}, 'refLbl', refLbl, 'rmed', median(Y.r), 'nR', nR, 'refRaw', refRaw);
        fprintf(fid, '\n%s %s: reference (%s) T - D %+.4f normMUA; %d RFs; median RF radius %.2f deg\n', DS{k}, AREAS{a}, refLbl, refRaw, nR, median(Y.r));
        for d_ = unique(Y.ds)'
            g_ = Y.ds == d_; pid = Y.pic * 10 + Y.bk;
            fprintf(fid, '   %-20s pictures %3d; with outer RFs %3d (%5d points), with between RFs %3d (%5d points)\n', d_, numel(unique(pid(g_))), ...
                numel(unique(pid(g_ & Y.cls == 1))), nnz(g_ & Y.cls == 1), numel(unique(pid(g_ & Y.cls == 3))), nnz(g_ & Y.cls == 3));
        end
        w0 = max(0.5, median(Y.r)); if a == 3 || CENTRE, w0 = 0.5; end; w1 = w0 + 1.5;   % V1/V4: just beyond one RF radius; IT (centre rule): 0.5-2 deg
        SEL = {Y.cls == 1 & Y.dC >= w0 & Y.dC <= w1, sprintf('outer side of T, %.1f-%.1f deg from T edge', w0, w1); Y.cls == 2, 'on T (RF centre)'; ...
               Y.cls == 3 & Y.dC >= w0 & Y.dC <= w1, sprintf('between, %.1f-%.1f deg from T edge', w0, w1); Y.cls == 3 & Y.s < 0.5, 'between, nearer T'; ...
               Y.cls == 3 & Y.s >= 0.5, 'between, nearer D'; Y.cls == 4, 'on D (RF centre)'; ...
               Y.cls == 5 & Y.dM >= w0 & Y.dM <= w1, sprintf('outer side of D, %.1f-%.1f deg from D edge', w0, w1)};
        mbs = cell(size(SEL, 1), 1);
        for i = 1:size(SEL, 1)
            sl = SEL{i, 1}; rv = accumarray(rid(sl), Y.v(sl), [nR 1], @mean, NaN); rvE = accumarray(rid(sl), Y.vE(sl), [nR 1], @mean, NaN);
            [m0, mb] = wmeanb(rv, rmk, Wb);
            if isempty(mb) || ~isfinite(m0), fprintf(fid, '   %-42s n/a (%d RFs)\n', SEL{i, 2}, sum(isfinite(rv))); mbs{i} = nan(1, NB); continue; end
            mbs{i} = 100 * mb ./ refb; ci = prctile(mbs{i}, [2.5 97.5]);
            fprintf(fid, ['   %-42s ' NF UN ' [' NF ' ' NF ']  early ' NF UN '  (%d RFs, %d points)\n'], SEL{i, 2}, 100 * m0 / refm, ci, ...
                100 * wmeanb(rvE, rmk, []) / refm, sum(isfinite(rv)), nnz(sl));
        end
        d = mbs{1} - mbs{3};                                    % outer (T side) - between
        fprintf(fid, ['   outer - between (%.1f-%.1f deg from T edge): ' NF UN ' [' NF ' ' NF '] (same bootstrap samples)\n'], w0, w1, mean(d), prctile(d, [2.5 97.5]));
    end
end

%% ---------------- figure ----------------
W = 18.3; H = 19.6;
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 W H], 'Color', 'w', 'PaperUnits', 'centimeters', ...
    'PaperSize', [W H], 'PaperPosition', [0 0 W H], 'Renderer', 'painters');
plab = @(x, y, s) annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [x y - 0.5 0.6 0.5], 'String', s, 'EdgeColor', 'none', ...
    'FontSize', 10, 'FontWeight', 'bold', 'Margin', 0, 'VerticalAlignment', 'top');

% ---- a: example pictures (grey, city) with V1 RF centres by class
yA = 14.25; hA = 4.85; wA = 6.3;
EXP = {MONK, 'comp_nat', 'comp_nat', 0, PPDM.(MONK); MONK, 'comp_back100', 'comp_back100', 2, PPDM.(MONK)};
if any(strcmp(POOL{1}, 'nat_9pos4')), EXP(1, :) = {MONK, 'nat_9pos4', '9pos_nat', 0, 22.85}; end   % more RFs outside the hull
for k = 1:2
    [I, pC, pM, zc, rc, ppd, cl] = example(EXP(k, :), X{k}, CACHE, OUT);
    ax = axes(fig, 'Units', 'centimeters', 'Position', [0.45 + (k - 1) * (wA + 0.3), yA, wA, hA]); hold(ax, 'on');
    if ~isempty(I), image(ax, 'XData', (1:size(I, 2)) - size(I, 2) / 2, 'YData', size(I, 1) / 2 - (1:size(I, 1)), 'CData', I); end
    plot(ax, real([pM; pM(1)]), imag([pM; pM(1)]), '-', 'Color', CD, 'LineWidth', 1.3);
    plot(ax, real([pC; pC(1)]), imag([pC; pC(1)]), '-', 'Color', CT, 'LineWidth', 1.3);
    nu = cl == 0 | cl == 5; scatter(ax, real(zc(nu)), imag(zc(nu)), 7, [0.85 0.85 0.85], 'o', 'LineWidth', 0.4);
    for c = 1:4, scatter(ax, real(zc(cl == c)), imag(zc(cl == c)), 9, CC(c, :), 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.25); end
    ap = [pC; pM]; xr = [min(real(ap)) max(real(ap))]; yr = [min(imag(ap)) max(imag(ap))];
    w = max(diff(xr), diff(yr) * wA / hA) / 2 * 1.06; cx = mean(xr); cy = mean(yr);
    axis(ax, 'equal'); xlim(ax, cx + [-w w]); ylim(ax, cy + [-w w] * hA / wA); axis(ax, 'off');
    plot(ax, cx + w * 0.93 - [2 * ppd 0], (cy - w * hA / wA * 0.88) * [1 1], 'w-', 'LineWidth', 1.8);
    text(ax, cx + w * 0.93 - ppd, cy - w * hA / wA * 0.88, ['2' char(176)], 'Color', 'w', 'FontSize', 6.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    text(ax, 0, 1.02, PNL{k}, 'Units', 'normalized', 'FontSize', 8, 'VerticalAlignment', 'bottom');
end
axk = axes(fig, 'Units', 'centimeters', 'Position', [13.65, yA, 4.45, hA], 'Visible', 'off'); hold(axk, 'on'); xlim(axk, [0 1]); ylim(axk, [0 1]);
text(axk, 0, 1.0, {'T = crocodile (green outline)', 'D = monkey (purple outline)'}, 'FontSize', 7.2, 'VerticalAlignment', 'top');
for c = 1:5
    y = 0.80 - (c - 1) * 0.07;
    if c <= 4
        plot(axk, 0.04, y, 'o', 'MarkerSize', 4.3, 'MarkerFaceColor', CC(c, :), 'MarkerEdgeColor', 'none'); text(axk, 0.10, y, ['V1 RF ' CLS{c}], 'FontSize', 6.5);
    else
        plot(axk, 0.04, y, 'o', 'MarkerSize', 4.3, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.7 0.7 0.7]); text(axk, 0.10, y, 'other background (not used)', 'FontSize', 6.5);
    end
end
y0 = 0.40; xs_ = [0 0.3 0.47 0.77 0.94]; lb = {'outer', 'T', 'between', 'D'};
for c = 1:4
    patch(axk, xs_([c c + 1 c + 1 c]) + [0.005 -0.005 -0.005 0.005], y0 + [-0.025 -0.025 0.025 0.025], CC(c, :), 'EdgeColor', 'none');
    text(axk, mean(xs_(c:c + 1)), y0 + 0.06, lb{c}, 'FontSize', 6.3, 'HorizontalAlignment', 'center', 'Color', CC(c, :) * 0.85);
end
if CENTRE, bgTxt = {'Background RFs: RF centre only (all areas;', 'RFs may partly cover the animals).'}; else, bgTxt = {'Background RFs (V1, V4): the whole RF disc', 'touches neither animal; IT: RF centre only.'}; end
text(axk, 0, 0.30, [bgTxt, {'Between: inside the joint hull of both animals,', 'can see D. Outer: outside the hull, not on the', 'open side of the angle, nearer T.', ...
    ['T' char(8722) 'D: crocodile target minus monkey'], 'target, same picture. Dashed: 40-100 ms.'}], 'FontSize', 6.2, 'Color', [0.3 0.3 0.3], 'VerticalAlignment', 'top');
plab(0.05, H - 0.1, 'a');

% ---- b-d: profiles (rows = area), per background: [outer | on T | between | on D] + outer vs between
hP = 2.75; hS = 0.32; yRow = [9.05 4.95 0.85]; wSeg = [1.6 0.85 1.6 0.85]; gS = 0.1; wC = 2.2; x0s = [1.45 10.0];
ylP = [-150 175];
for k = 1:2
    for a = 1:3
        Q = P{k, a}; xs = x0s(k); yb = yRow(a) + hS + 0.1;
        yl = ylP; refL = 100;
        if RAW                                                   % common scale per area: largest on-T / on-D level of both backgrounds
            mm = max(abs([P{1, a}.Sg{2}.mu P{1, a}.Sg{4}.mu P{2, a}.Sg{2}.mu P{2, a}.Sg{4}.mu]), [], 'omitnan');
            yl = [-1.35 1.55] * mm; refL = Q.refRaw;
        end
        XLs = {[0 XY(a)], [0 DMAX], [0 1], [0 DMAX]};
        for c = 1:4
            S = Q.Sg{c};
            ax = axes(fig, 'Units', 'centimeters', 'Position', [xs, yb, wSeg(c), hP]); hold(ax, 'on');
            if c == 2 || c == 4, patch(ax, XLs{c}([1 2 2 1]), yl([1 1 2 2]), CTD(1 + (c == 4), :), 'FaceAlpha', 0.10, 'EdgeColor', 'none'); end
            plot(ax, XLs{c}, [0 0], '-', 'Color', CZ, 'LineWidth', 0.5);
            plot(ax, XLs{c}, [refL refL], ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5); plot(ax, XLs{c}, -[refL refL], ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
            band(ax, S.xc, S.mu, S.lo, S.hi, CK, 1.4);
            plot(ax, S.xc, S.muE, '--', 'Color', CE, 'LineWidth', 0.7);
            fmt(ax); xlim(ax, XLs{c}); ylim(ax, yl); set(ax, 'XTickLabel', []); if ~RAW, set(ax, 'YTick', [-100 0 100]); end
            if c == 1, set(ax, 'XDir', 'reverse'); end
            if c > 1, set(ax, 'YColor', 'none'); elseif k == 2, set(ax, 'YTickLabel', []); end
            if all(~isfinite(S.mu)) && (c == 1 || c == 3)
                text(ax, 0.5, 0.5, {'no RF lies', 'fully on the', 'background'}, 'Units', 'normalized', 'FontSize', 6, 'Color', [0.5 0.5 0.5], 'HorizontalAlignment', 'center');
            end
            ylab = ['T' char(8722) 'D (% of ' Q.refLbl ')']; if RAW, ylab = ['T' char(8722) 'D (normMUA)']; end
            if c == 1 && k == 1, ylabel(ax, {AREAS{a}, ylab}, 'FontSize', 7.2); end
            if (a == 3 || CENTRE) && (c == 1 || c == 3), text(ax, 0.5, 0.04, 'RF centre only', 'Units', 'normalized', 'FontSize', 5.5, 'Color', [0.45 0.45 0.45], 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom'); end
            if a == 1 && c == 1, text(ax, 0, 1.12, PNL{k}, 'Units', 'normalized', 'FontSize', 8.5, 'VerticalAlignment', 'bottom'); end
            axs = axes(fig, 'Units', 'centimeters', 'Position', [xs, yRow(a), wSeg(c), hS]); hold(axs, 'on');
            patch(axs, XLs{c}([1 2 2 1]), [0.55 0.55 1 1], CC(c, :), 'EdgeColor', 'none');
            xlim(axs, XLs{c}); ylim(axs, [0 1]); fmt(axs); set(axs, 'YColor', 'none', 'XColor', [0.3 0.3 0.3]);
            switch c
                case 1, set(axs, 'XDir', 'reverse', 'XTick', (1 + (a == 3)):(1 + (a == 3)):XY(a)); xlabel(axs, ['outer (' char(176) ')'], 'FontSize', 6.5);
                case 2, set(axs, 'XTick', []); xlabel(axs, 'in T', 'FontSize', 6.5);
                case 3, set(axs, 'XTick', [0 0.5 1], 'XTickLabel', []); xlabel(axs, ['T' char(8594) 'D'], 'FontSize', 6.5);
                case 4, set(axs, 'XTick', []); xlabel(axs, 'in D', 'FontSize', 6.5);
            end
            xs = xs + wSeg(c) + gS;
        end
        ax = axes(fig, 'Units', 'centimeters', 'Position', [x0s(k) + sum(wSeg) + 3 * gS + 0.75, yb, wC, hP]); hold(ax, 'on');
        plot(ax, [0 XY(a)], [0 0], '-', 'Color', CZ, 'LineWidth', 0.5); plot(ax, [0 XY(a)], [refL refL], ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
        band(ax, Q.Cmp{1}.xc, Q.Cmp{1}.mu, Q.Cmp{1}.lo, Q.Cmp{1}.hi, CY * 0.9, 1.3);
        band(ax, Q.Cmp{2}.xc, Q.Cmp{2}.mu, Q.Cmp{2}.lo, Q.Cmp{2}.hi, CO, 1.3);
        fmt(ax); xlim(ax, [0 XY(a)]); ylim(ax, yl); set(ax, 'YTickLabel', [], 'XTick', 0:(1 + (a == 3)):XY(a)); if ~RAW, set(ax, 'YTick', [-100 0 100]); end
        xlabel(ax, ['from T edge (' char(176) ')'], 'FontSize', 6.5);
        if all(~isfinite(Q.Cmp{1}.mu)) && all(~isfinite(Q.Cmp{2}.mu))
            text(ax, 0.5, 0.5, {'IT RFs are larger than', 'the gaps: none lies fully', 'on the background'}, 'Units', 'normalized', 'FontSize', 6, 'Color', [0.5 0.5 0.5], 'HorizontalAlignment', 'center');
        end
        if a == 1
            text(ax, 0.98, 0.98, 'outer', 'Units', 'normalized', 'Color', CY * 0.85, 'FontSize', 6.5, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
            text(ax, 0.98, 0.86, 'between', 'Units', 'normalized', 'Color', CO, 'FontSize', 6.5, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
        end
    end
end
plab(0.05, yRow(1) + hS + hP + 1.05, 'b'); plab(0.05, yRow(2) + hS + hP + 0.6, 'c'); plab(0.05, yRow(3) + hS + hP + 0.6, 'd');

%% ---------------- check: RF classes on example pictures ----------------
% N pictures (sites used here) + F comp_back100 picture 13 (geometry only, F sites of the bg_extent cache)
CHK = {};
for k = 1:2
    q = X{k}(X{k}.area == 1, :); [g, kk] = findgroups(q(:, {'ds', 'M', 'pic', 'bk'}));
    nb_ = splitapply(@(c) nnz(c == 1 | c == 3), q.cls, g); [~, ord] = sort(nb_, 'descend'); ord = ord(round(linspace(1, min(numel(ord), 40), 4)));
    for e = 1:4, CHK(end + 1, :) = {char(kk.ds(ord(e))), char(kk.M(ord(e))), kk.pic(ord(e)), kk.bk(ord(e)), -inf, ['_all' MONK]}; end %#ok<SAGROW>
end
CHK(end + 1, :) = {'comp_back100', 'F', 13, 2, 0.5, ''};
fc = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 30 14.8], 'Color', 'w');
for e = 1:size(CHK, 1)
    [ds_, M, j, bk_, th, tag] = CHK{e, :};
    L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds_)), 'Dk'); s_ = L_.Dk.site;
    keep = find(s_.snr >= th & ~s_.noisy);
    R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds_)), 'stim'); st = R.stim;
    key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
    i2 = find(st.fg == 2); i1 = find(st.fg == 1); [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
    [pP, pS] = polys(st, pairs(j, 1), L_.Dk.TPL); if st.cls(pairs(j, 1)) == 1, pC = pP; pM = pS; else, pC = pS; pM = pP; end
    L2 = load(fullfile(RD, sprintf('bge_obs_%s%s.mat', ds_, tag)), 'X'); q = L2.X;
    q = q(q.M == M & q.pic == j & q.bk == bk_ & q.area == 1 & q.A == q.A(find(q.M == M & q.pic == j, 1)), :);
    z = s_.c(keep(q.site));
    [btw, fac, inH, oOK, hb, gapE] = between_rule(z, pC, pM);
    oC = inpolygon(real(z), imag(z), real(pC), imag(pC)); oM = inpolygon(real(z), imag(z), real(pM), imag(pM));
    [dC_, ~] = near_poly(z, pC); [dM_, ~] = near_poly(z, pM);
    rr_ = s_.r(keep(q.site)); clr = ~oC & ~oM & dC_ > rr_ & dM_ > rr_;      % RF disc touches neither animal
    c = zeros(numel(z), 3) + 0.85; ou = ~oC & ~oM & oOK & dC_ < dM_ & clr; ouD = ~oC & ~oM & oOK & dM_ <= dC_ & clr; bt = btw & clr;
    c(ou, :) = repmat(CY, nnz(ou), 1); c(ouD, :) = repmat([0.98 0.90 0.60], nnz(ouD), 1);
    c(oC, :) = repmat(CR, nnz(oC), 1); c(bt, :) = repmat(CO, nnz(bt), 1); c(oM, :) = repmat(CB, nnz(oM), 1);
    col_ = mod(e - 1, 5); row_ = floor((e - 1) / 5);
    ax = axes(fc, 'Units', 'centimeters', 'Position', [0.3 + col_ * 5.9, 8.3 - row_ * 6.4, 5.7, 5.9]); hold(ax, 'on');
    fill(ax, real(pC), imag(pC), CT, 'FaceAlpha', 0.25, 'EdgeColor', CT); fill(ax, real(pM), imag(pM), CD, 'FaceAlpha', 0.25, 'EdgeColor', CD);
    plot(ax, real([hb; hb(1)]), imag([hb; hb(1)]), ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.6);
    for g_ = 1:size(gapE, 1), plot(ax, real(gapE(g_, :)), imag(gapE(g_, :)), '-', 'Color', [0.85 0.1 0.1], 'LineWidth', 1.2); end
    scatter(ax, real(z), imag(z), 10, c, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.2);
    axis(ax, 'equal', 'off'); title(ax, sprintf('%s %s pic %d', ds_, M, j), 'Interpreter', 'none', 'FontSize', 7);
end
annotation(fc, 'textbox', 'Units', 'centimeters', 'Position', [0.3 0.15 29 1.4], 'EdgeColor', 'none', 'FontSize', 7, 'String', ...
    ['V1 RF centres: red on T (crocodile, green), blue on D (monkey, purple), orange between (inside the dotted joint hull, seeing the other animal), ' ...
     'yellow outer next to T, pale yellow outer next to D (outside the hull, not beyond a gap edge), grey not used: beyond a gap edge (red line: hull edge spanning empty space between the animals), or in a pocket of one animal. ' ...
     'Before the distance cutoff (outer kept up to the 95th percentile of between distances).']);
exportgraphics(fc, fullfile(FIG, ['xs_class_check' SFX '.png']), 'Resolution', 200); close(fc);

print(fig, fullfile(FIG, ['xs_nat' OSFX '.pdf']), '-dpdf', '-painters');
print(fig, fullfile(FIG, ['xs_nat' OSFX '.png']), '-dpng', '-r300');
close(fig); fclose(fid);
type(fullfile(FIG, ['xs_nat_stats' OSFX '.txt']));

%% ===================================================================
function S = prof(Y, rid, rmk, Wb, refm, refb, sel, x, E)
% per bin: RF mean of T - D (and early) over its projections -> mean over RFs, % of the reference; bootstrap CI
nb = numel(E) - 1; nR = numel(rmk); S.xc = (E(1:end - 1) + E(2:end)) / 2;
S.mu = nan(1, nb); S.lo = S.mu; S.hi = S.mu; S.muE = S.mu; S.nRF = zeros(1, nb);
[~, ~, b] = histcounts(x, E); b(~sel) = 0;
for i = 1:nb
    s = b == i; if ~any(s), continue; end
    rv = accumarray(rid(s), Y.v(s), [nR 1], @mean, NaN); rvE = accumarray(rid(s), Y.vE(s), [nR 1], @mean, NaN);
    S.nRF(i) = sum(isfinite(rv));
    cnt = accumarray(rmk(isfinite(rv)), 1, [2 1]); if any(cnt(unique(rmk)) < 15), continue; end
    [m0, mb] = wmeanb(rv, rmk, Wb);
    S.mu(i) = 100 * m0 / refm; ci = prctile(100 * mb ./ refb, [2.5 97.5]); S.lo(i) = ci(1); S.hi(i) = ci(2);
    S.muE(i) = 100 * wmeanb(rvE, rmk, []) / refm;
end
end

function W = bootw(mk, NB)
% bootstrap counts: resample RFs within each monkey; column 0 = none
n = numel(mk); W = zeros(n, NB);
for M = 1:2
    s = find(mk == M); if isempty(s), continue; end
    for i = 1:NB, W(:, i) = W(:, i) + accumarray(s(randi(numel(s), numel(s), 1)), 1, [n 1]); end
end
end

function [m, mb] = wmeanb(v, mk, W)
% mean over RFs per monkey (>= 5 RFs), mean of monkeys; mb = the same per bootstrap column
c = []; cb = [];
for M = 1:2
    s = mk == M & isfinite(v); if nnz(s) < 5, continue; end
    c(end + 1) = mean(v(s)); %#ok<AGROW>
    if ~isempty(W), cb(end + 1, :) = (v(s)' * W(s, :)) ./ max(sum(W(s, :), 1), eps); end %#ok<AGROW>
end
m = mean(c); if isempty(c), m = NaN; end
mb = []; if ~isempty(W), mb = mean(cb, 1); end
end

function [I, pC, pM, zc, rc, ppd, cl] = example(EX, Y, CACHE, OUT)
% picture (crocodile target) with the most V1 RFs on the background, both sides
[M, ds, fold, bk, ppd] = EX{:};
B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];
q = Y(Y.M == M & Y.area == 1 & Y.ds == ds, :); if bk > 0, q = q(q.bk == bk, :); end
[g, kk] = findgroups(q.pic); sc = splitapply(@(c) 1000 * sum(accumarray(max(c, 1), double(c > 0), [5 1]) >= 3) + nnz(c == 1 | c == 3), q.cls, g);
[~, bi] = max(sc); pic = kk(bi);
L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = L_.Dk; s = Dk.site;
R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'trialStim'); st = R.stim;
key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
i2 = find(st.fg == 2); i1 = find(st.fg == 1);
[f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
g1 = pairs(pic, 1); cP = st.cls(g1); cS = 3 - cP;
pP = st.aP(g1) * Dk.TPL(cP).w(:) + st.bP(g1);
if st.refl(g1), pS = st.aS(g1) * conj(Dk.TPL(cS).w(:)) + st.bS(g1); else, pS = st.aS(g1) * Dk.TPL(cS).w(:) + st.bS(g1); end
if cP == 1, pC = pP; pM = pS; gi = pairs(pic, 1); else, pC = pS; pM = pP; gi = pairs(pic, 2); end
th = -inf;
keep = find(s.snr >= th & ~s.noisy); qq = q(q.pic == pic, :);
zc = s.c(keep(qq.site)); rc = s.r(keep(qq.site)); cl = qq.cls;
Cv = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, ds)), 'T'); keepT = true(height(Cv.T), 1);
if bk > 0, K_ = load(fullfile(CACHE, sprintf('bk_%s_%s.mat', M, ds)), 'AL8'); keepT = K_.AL8(Cv.T.trial) == bk; end
zz = Cv.T.z(R.trialStim == gi & keepT); I = [];
if ~isempty(zz)
    f = sprintf('%s_stims%smonkey%s%s%s%s%03d.bmp', B, filesep, M, filesep, fold, filesep, mode(zz));
    if isfile(f), I = imread(f); if size(I, 3) == 1, I = repmat(I, 1, 1, 3); end, end
end
end

function [btw, facing, inHull, outerOK, hb, gapE] = between_rule(z, pC, pM)
% Classes of background RF centres relative to the two animals (user's sketch, 2026-11-24):
%   between : inside the convex hull of both animals and able to see the other animal (straight line to
%             its closest point, or to any of 12 points along its outline, not blocked by the nearer animal);
%             hull points that cannot see the other animal lie in a pocket of one animal's own outline.
%   outer   : outside the hull, unless the closest hull point lies on a GAP edge - a hull edge that spans
%             empty space from one animal to the other (it closes the open side of the angle between them);
%             RFs beyond a gap edge are not used.
% gapE: [start end] of the gap edges (for drawing).
[dC, nC] = near_poly(z, pC); [dM, nM] = near_poly(z, pM);
nearC = dC <= dM;
pCs = pC(1:4:end); pMs = pM(1:4:end);
iC = round(linspace(1, numel(pC), 13)); iC = iC(1:12); iM = round(linspace(1, numel(pM), 13)); iM = iM(1:12);
tt = linspace(0.02, 0.98, 40);
facing = false(numel(z), 1);
for side = 1:2
    if side == 1, r = find(nearC); blk = pCs; tgt = [nM(r), repmat(pM(iM).', numel(r), 1)];
    else,         r = find(~nearC); blk = pMs; tgt = [nC(r), repmat(pC(iC).', numel(r), 1)]; end
    if isempty(r), continue; end
    zz = z(r); vis = false(numel(r), 1);
    for q = 1:size(tgt, 2)
        todo = find(~vis); if isempty(todo), break; end
        seg = zz(todo) + (tgt(todo, q) - zz(todo)) .* tt;
        inB = reshape(inpolygon(real(seg(:)), imag(seg(:)), real(blk), imag(blk)), size(seg));
        vis(todo(~any(inB, 2))) = true;
    end
    facing(r) = vis;
end
pb = [pC; pM]; lab = [ones(numel(pC), 1); 2 * ones(numel(pM), 1)];
kh = convhull(real(pb), imag(pb)); hb = pb(kh); hl = lab(kh);
inHull = inpolygon(real(z), imag(z), real(hb), imag(hb));
% gap edges: endpoints on different animals and the edge's middle part lies over background
TOL = 3;                                                        % px
ne = numel(hb) - 1; isGap = false(ne, 1);
for e = 1:ne
    if hl(e) == hl(e + 1), continue; end
    mpt = hb(e) + (hb(e + 1) - hb(e)) * [0.25; 0.5; 0.75];
    onA = inpolygon(real(mpt), imag(mpt), real(pC), imag(pC)) | inpolygon(real(mpt), imag(mpt), real(pM), imag(pM));
    dA = min(near_poly(mpt, pC), near_poly(mpt, pM));
    isGap(e) = any(~onA & dA > TOL);
end
gapE = [hb(find(isGap)), hb(find(isGap) + 1)];
% outside points: nearest hull edge and position along it
outerOK = false(numel(z), 1); o = find(~inHull);
if ~isempty(o)
    best = inf(numel(o), 1); bE = zeros(numel(o), 1); bT = zeros(numel(o), 1); zo = z(o);
    for e = 1:ne
        a = hb(e); ab = hb(e + 1) - a; L2 = max(abs(ab) ^ 2, eps);
        t = real((zo - a) .* conj(ab)) / L2; tc = min(max(t, 0), 1); d = abs(zo - (a + tc * ab));
        u = d < best; best(u) = d(u); bE(u) = e; bT(u) = t(u);
    end
    beyondGap = isGap(bE) & bT > 0 & bT < 1;
    outerOK(o) = ~beyondGap;
end
oC = inpolygon(real(z), imag(z), real(pC), imag(pC)); oM = inpolygon(real(z), imag(z), real(pM), imag(pM));
btw = ~oC & ~oM & facing & inHull;
end

function [pP, pS] = polys(st, gi, TPL)
cP = st.cls(gi); cS = 3 - cP;
pP = st.aP(gi) * TPL(cP).w(:) + st.bP(gi);
if st.refl(gi), pS = st.aS(gi) * conj(TPL(cS).w(:)) + st.bS(gi); else, pS = st.aS(gi) * TPL(cS).w(:) + st.bS(gi); end
end

function [d, q] = near_poly(p, poly)
a = poly(:); b = a([2:end 1]); ab = b - a; L2 = abs(ab) .^ 2; L2(L2 == 0) = eps;
d = inf(numel(p), 1); q = complex(nan(numel(p), 1));
for s = 1:numel(a)
    t = real((p - a(s)) .* conj(ab(s))) / L2(s); t = min(max(t, 0), 1);
    c = a(s) + t * ab(s); dd = abs(p - c); u = dd < d; d(u) = dd(u); q(u) = c(u);
end
end

function band(ax, x, m, lo, hi, col, lw)
ok = isfinite(m); if ~any(ok), return; end
d = diff([0 ok 0]); st = find(d == 1); en = find(d == -1) - 1;
for r = 1:numel(st)
    k = st(r):en(r); okc = k(isfinite(lo(k)));
    if numel(okc) > 1, fill(ax, [x(okc) fliplr(x(okc))], [lo(okc) fliplr(hi(okc))], col, 'EdgeColor', 'none', 'FaceAlpha', 0.22); end
    plot(ax, x(k), m(k), '-', 'Color', col, 'LineWidth', lw);
end
end

function fmt(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.5, 'TickLength', [0.02 0.02]);
end
