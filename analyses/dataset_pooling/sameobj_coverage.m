%% sameobj_coverage.m
% Which datasets are in each same-object pool, one example stimulus per
% dataset, and how the RFs used in the analysis (sameobj_pool.m, sites
% SNR_day >= 5 by default) cover the two animals of that example: every
% observation's RF disc (site x picture, RF on one animal) is carried into
% the animal's template frame and from there onto the example picture,
% clipped to that animal. Map value = number of distinct sites whose RF
% covers the point (N and F together); % covered = share of the animal's
% area covered by >= MIN_SITES sites, per monkey and pooled.
% Last row: all datasets of the pool merged, on the first dataset's example.
% Example pictures: monkey F bitmaps (_stims/monkeyF/<folder>/NNN.bmp; N has
% no back_grid4 bitmaps); a bitmap is accepted when its animal pixels
% (differing from the set's median image) match the geometry (IoU).
% Output: results/dataset_pooling/sameobj/sameobj_coverage_<pool>_<SEL>.png/.pdf
% MODES 'modulation': same layout, but the area columns show the late
% (200-500 ms) attentional modulation (animal in RF target - distractor) of
% sameobj_pool.m (sameobj_<pool>.mat, OBS.m), kernel-smoothed over the
% observations in the example picture's frame (s.d. per area from the measured RF
% sizes, same deg in every row, sameobj_rf_kernel.m; KMODE 'fixed' = KERNEL template
% units x the animal's scale in the example), N+F = coverage-weighted mean of the
% monkey maps; numbers = site means (RES.est) per dataset / merged.
% Output: sameobj_latemod_<pool>_<SEL>[_rfk].png/.pdf (_rfk = KMODE 'rf')
%
% Inputs (workspace, optional): POOLS_RUN, SEL ('day5' | 'lines' | 'lines2' | 'att'), MIN_SITES,
%   MODES ({'coverage', 'modulation'})

if ~exist('POOLS_RUN', 'var'), POOLS_RUN = {'grey', 'city', 'jungle'}; end
if ~exist('SEL', 'var'), SEL = 'day5'; end
SLAB = struct('day5', 'SNR_{day} \geq 5', 'lines', 'lines SNR (N > 0.7, F > 0.5)', 'lines2', 'lines SNR + SNR_{day} \geq 2', 'att', 'with attention effect (p < 0.05)'); STX = SLAB.(SEL);
if ~exist('MIN_SITES', 'var'), MIN_SITES = 5; end
if ~exist('MODES', 'var'), MODES = {'coverage', 'modulation'}; end
if ~exist('KMODE', 'var'), KMODE = 'rf'; end      % 'rf' = one s.d. per area from the RF sizes (sameobj_rf_kernel.m) | 'fixed' = KERNEL template units
if ~exist('KFRAC', 'var'), KFRAC = 0.5; end       % kernel s.d. = KFRAC x RF-size s.d. (KMODE 'rf'); suffix _rfk (1) or _rfk<100*KFRAC>
MIN_W = 8;                                        % as sameobj_pool.m: full opacity from 8 nearby observations
SNR_TH = struct('N', 0.7, 'F', 0.5);
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
FIG = fullfile(OUT, 'sameobj'); CACHE = fullfile(FIG, 'cache');
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
EXM = 'F'; HX = 512; HY = 384;
POOL.grey = {'comp_nat', 'nat_9pos4'};
POOL.city = {'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
POOL.jungle = {'comp_back100_jungle', 'comp_half_jungle'};
FOLDER = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}, ...
    {'comp_nat', '9pos_nat', 'comp_back100', 'comp_half', 'back_grid', 'back_grid_half_NEW'});
DESC = containers.Map( ...
    {'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}, ...
    {{'comp\_nat (2022 N / 2024 F)', 'natural animals, grey', 'targeted RF on growth cone 2/4/6,', 'random rotation, RF-tied scale'}, ...
     {'nat\_9pos4 (2024)', 'natural animals, grey', '9 RF positions on an arc', 'around the start cue (GC 6)'}, ...
     {'comp\_back100 (2022 N / 2024 F)', 'natural animals, city (jungle', 'trials not used); GC 2/4/6,', 'random rotation'}, ...
     {'comp\_half intact (2023 N / 2024 F)', 'natural animals, city trials;', 'GC 2/4/6, interleaved with', 'chimeras (not used)'}, ...
     {'back\_grid4 (2024)', 'natural animals, city;', 'targeted RF on each of 35', 'growth cones, scale 0.7'}, ...
     {'back\_grid\_half\_NEW1 (2025)', 'natural animals, city;', 'picture translated over a', '60-point screen grid, angle 0'}});
DESC('comp_back100_jungle') = {'comp\_back100 (2022 N / 2024 F)', 'natural animals, jungle (city', 'trials not used); GC 2/4/6,', 'random rotation'};
DESC('comp_half_jungle') = {'comp\_half intact (2023 N / 2024 F)', 'natural animals, jungle trials;', 'GC 2/4/6, interleaved with', 'chimeras (not used)'};
BKSEL = containers.Map({'comp_back100', 'comp_half', 'comp_back100_jungle', 'comp_half_jungle'}, {2, 2, 1, 1});
AREAS = {'V1', 'V4', 'IT'};
OBJC = [0.85 0.55 0.10; 0.20 0.55 0.85];          % outline colours: crocodile, monkey
CLSN = {'Crocodile', 'Monkey'};                    % animal classes 1, 2
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
CMAP = [linspace(1, 0.99, 64)' linspace(0.95, 0.35, 64)' linspace(0.55, 0.05, 64)'; ...
        linspace(0.99, 0.55, 64)' linspace(0.35, 0.0, 64)' linspace(0.05, 0.25, 64)'];   % yellow -> red -> dark
cm = load([B '_code' filesep 'cmap_3d.mat']); CMAPD = cm.cmap_3d;                  % diverging map of the lines movies

for ip = 1:numel(POOLS_RUN)
    pool = POOLS_RUN{ip}; SETS = POOL.(pool); nK = numel(SETS);
    if strcmp(SEL, 'att'), for M = 'NF', ATT.(M) = sameobj_att_sites(CACHE, SETS, M); end, end
    EX = cell(1, nK); DSOBS = cell(1, nK); INFO = cell(1, nK); CUEC = cell(1, nK);
    for k = 1:nK
        ds = SETS{k};
        %% example picture (monkey F bitmaps)
        base = regexprep(ds, '_jungle$', '');
        EX{k} = pick_example(EXM, ds, FOLDER(base), BKSEL, OUT, CACHE, B, HX, HY);
        %% start-cue points used in this dataset: both animals start at the shared point s;
        % the target-defining (P) animal starts at template cue cc (1 or 2), the other at cue 1
        CU = zeros(2, 2);
        for M = 'NF'
            C_ = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, base)), 'T'); T_ = C_.T;
            if isKey(BKSEL, ds)
                L_ = load(fullfile(CACHE, sprintf('bk_%s_%s.mat', M, base)), 'AL8'); T_ = T_(L_.AL8(T_.trial) == BKSEL(ds), :);
            end
            for c = 1:2, for q = 1:2, CU(c, q) = CU(c, q) + sum((T_.cls == c & T_.cc == q) | (T_.cls ~= c & q == 1)); end, end
        end
        CUEC{k} = CU;
        fprintf('%s %s start-cue use (rows crocodile, monkey; cols cue 1, 2): %s\n', pool, ds, mat2str(round(100 * CU ./ sum(CU, 2))));
        fprintf('%s %s: example z %d (geometry %d), IoU %.2f, %d candidates checked\n', pool, ds, EX{k}.z, EX{k}.g, EX{k}.iou, EX{k}.nChecked);
        %% RF discs in template frame, per monkey
        D = struct('mk', [], 'ch', [], 'area', [], 'cls', [], 'w', [], 'rho', []);
        inf_ = struct();
        for M = 'NF'
            L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = L_.Dk;
            R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, base)), 'stim'); st = R.stim;
            s = Dk.site; ob = Dk.obs;
            switch SEL
                case 'day5',   pass = s.snrDay >= 5 & ~s.noisy;
                case 'lines',  pass = s.snr >= SNR_TH.(M) & ~s.noisy;
                case 'att',    pass = ATT.(M).sig(s.ch) & ~s.noisy;
                case 'lines2', pass = s.snr >= SNR_TH.(M) & s.snrDay >= 2 & ~s.noisy;
            end
            r = find(pass(ob.site));
            c = s.c(ob.site(r)); rr = s.r(ob.site(r)); g = ob.g2(r); isP = ob.sg(r) > 0;
            a = st.aS(g); b = st.bS(g); a(isP) = st.aP(g(isP)); b(isP) = st.bP(g(isP));
            w = (c - b) ./ a; rf = st.refl(g) & ~isP; w(rf) = conj(w(rf));
            D.mk = [D.mk; repmat(M, numel(r), 1)]; D.ch = [D.ch; s.ch(ob.site(r))]; D.area = [D.area; s.area(ob.site(r))];
            D.cls = [D.cls; ob.cls(r)]; D.w = [D.w; w]; D.rho = [D.rho; rr ./ abs(a)];
            inf_.(M) = struct('nTr', Dk.nTrials, 'nPairs', Dk.nPairs, 'nSite', arrayfun(@(q) numel(unique(s.ch(ob.site(r(s.area(ob.site(r)) == q))))), 1:3));
        end
        DSOBS{k} = D; INFO{k} = inf_;
    end

    %% coverage counts per row (dataset / merged) and area
    nR = nK + 1; CNTM = cell(nR, 3); VMAX = zeros(1, 3);
    for row = 1:nR
        if row <= nK, ks = row; ex = EX{row}; else, ks = 1:nK; ex = EX{1}; end
        anim = ex.objMask{1} | ex.objMask{2};
        for a = 1:3
            z0 = zeros(size(ex.objMask{1})); cntM = struct('N', z0, 'F', z0);
            for M = 'NF'
                for cl = 1:2
                    cE = []; rE = []; sid = [];
                    for k = ks
                        D = DSOBS{k}; s = D.area == a & D.cls == cl & D.mk == M;
                        if ~any(s), continue; end
                        % disc in the example frame (screen coordinates of the example)
                        cE = [cE; ex.A(cl) * transform(D.w(s), ex.refl(cl)) + ex.Bp(cl)]; %#ok<AGROW>
                        rE = [rE; D.rho(s) * abs(ex.A(cl))]; sid = [sid; D.ch(s)]; %#ok<AGROW>
                    end
                    % a channel recorded in several datasets counts once (union of its RFs)
                    if ~isempty(sid), cntM.(M) = cntM.(M) + add_sites(z0, sid, cE, rE, ex, cl); end
                end
            end
            CNTM{row, a} = cntM; c_ = cntM.N + cntM.F; VMAX(a) = max(VMAX(a), max(c_(anim)));
        end
    end

    %% late modulation maps per row and area (observations of sameobj_pool.m)
    if any(strcmp(MODES, 'modulation'))
        Sr = load(fullfile(FIG, sprintf('sameobj_%s.mat', pool)), 'RES', 'OBS', 'SETS', 'KERNEL', 'RULES');
        assert(isequal(Sr.SETS, SETS), 'sameobj_%s.mat holds other datasets', pool);
        ri = find(strcmp(Sr.RULES, SEL)); assert(~isempty(ri), 'modulation maps only for SEL lines / day5 / att');
        MODM = cell(nR, 3); MEST = cell(nR, 3); CLM = zeros(1, 3); RFK = sameobj_rf_kernel(CACHE);
        for row = 1:nR
            if row <= nK, ks = row; ex = EX{row}; kq = row; else, ks = 1:nK; ex = EX{1}; kq = 0; end
            sz = size(ex.objMask{1});
            exppd = 22.85; if row <= nK && strcmp(SETS{row}, 'back_grid_half_NEW1'), exppd = 25.62; end   % px/deg of the example (F)
            for a = 1:3
                % the cued animal (fg 2, start cue on it) is the target in the example:
                % target animal = T - D (enhancement), distractor animal = D - T (suppression)
                mp = struct(); e = struct('cls', nan(2, 2), 'nCls', zeros(2, 2));     % animal x monkey
                for im = 1:2
                    M = 'NF'; M = M(im);
                    O = Sr.OBS.(M); Mp = zeros(sz); Wt = Mp;
                    for cl = 1:2
                        sgn = 1 - 2 * (cl ~= ex.cP);
                        s = O.area == a & O.pass(:, ri) & O.cls == cl & ismember(O.k, ks);
                        pE = ex.A(cl) * transform(O.w(s), ex.refl(cl)) + ex.Bp(cl);
                        if strcmp(KMODE, 'rf'), sd = KFRAC * RFK.sd(a) * exppd; else, sd = Sr.KERNEL(a) * abs(ex.A(cl)); end
                        [m_, w_] = kernel_px(real(pE) - ex.x0, ex.y0 - imag(pE), sgn * O.m(s), sd, sz);
                        Mp(ex.objMask{cl}) = m_(ex.objMask{cl}); Wt(ex.objMask{cl}) = w_(ex.objMask{cl});
                        if any(s)                                   % site means on this animal
                            [u_, ~, j_] = unique(O.ch(s));
                            e.cls(cl, im) = sgn * mean(accumarray(j_, O.m(s)) ./ accumarray(j_, 1)); e.nCls(cl, im) = numel(u_);
                        end
                    end
                    mp.(M) = Mp; mp.(['w' M]) = min(1, Wt / MIN_W);
                end
                mp.NF = (mp.wN .* mp.N + mp.wF .* mp.F) ./ max(mp.wN + mp.wF, eps); mp.wNF = max(mp.wN, mp.wF);
                MODM{row, a} = mp; e.cP = ex.cP;
                e.NFcls = mean(e.cls, 2, 'omitnan');                  % N+F = mean of the monkeys
                for MK = {'N', 'F', 'NF'}
                    X = Sr.RES.(MK{1}); q = find([X.G.a] == a & [X.G.r] == ri & [X.G.k] == kq);
                    e.(MK{1}) = X.est(q); e.(['n' MK{1}]) = X.nSite(q);
                end
                MEST{row, a} = e;
                CLM(a) = max(CLM(a), prctile(abs(mp.NF(mp.wNF > 0.5)), 95));
            end
        end
        CLM = max(0.06, 0.02 * ceil(CLM / 0.02));
    end

  WHAT = {'RF coverage', 'late attentional modulation'};
  for imode = 1:numel(MODES)
    isCov = strcmp(MODES{imode}, 'coverage');
    %% figure
    cw = [3.8 5.4 5.4 5.4 5.4]; rh = 3.6; top = 1.2;
    W = sum(cw) + 1.0; H = nR * rh + top + 1.4;
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 W H], 'Visible', 'off', ...
        'DefaultAxesFontSize', 6.5, 'DefaultTextFontSize', 6.5);
    COVTXT = strings(nR, 3);
    for row = 1:nR
        if row <= nK, ks = row; ex = EX{row}; else, ks = 1:nK; ex = EX{1}; end
        y0 = H - top - row * rh + 0.15;
        CU = sum(cat(3, CUEC{ks}), 3); ex.U = CU ./ sum(CU, 2);      % start-point use: animal x template end
        if all(max(ex.U, [], 2) > 0.995), stxt = {'start: always the same end'};
        else, stxt = {sprintf('start: either end (%.0f / %.0f%%)', 100 * max(ex.U(:)), 100 - 100 * max(ex.U(:)))}; end
        % text column
        ax = axes(fig, 'Units', 'centimeters', 'Position', [0.3 y0 cw(1) rh - 0.3], 'Visible', 'off'); hold(ax, 'on');
        if row <= nK
            dsc = DESC(SETS{row}); I = INFO{row};
            txt = [{['\bf' dsc{1} '\rm']}, dsc(2:end), ...
                {sprintf('N: %d layouts, %d trials', I.N.nPairs, I.N.nTr), sprintf('F: %d layouts, %d trials', I.F.nPairs, I.F.nTr), ...
                 sprintf('sites N %d/%d/%d, F %d/%d/%d', I.N.nSite, I.F.nSite), '(V1 / V4 / IT)'}, stxt];
        else
            txt = {'\bfAll datasets merged\rm', sprintf('%d datasets, shown on', nK), 'the first example'};
        end
        text(ax, 0, 1, txt, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 6.5, 'Interpreter', 'tex');
        % example picture: its start point and the two end points
        ax = axes(fig, 'Units', 'centimeters', 'Position', [0.3 + cw(1) y0 cw(2) - 0.15 rh - 0.3]);
        show_example(ax, ex, [], OBJC, HX, HY, []);
        if row == 1, title(ax, 'Example stimulus', 'FontWeight', 'normal', 'FontSize', 8); end
        % late modulation per area
        for a = 1:3
            if isCov, continue; end
            mp = MODM{row, a}; e = MEST{row, a};
            ax = axes(fig, 'Units', 'centimeters', 'Position', [0.3 + sum(cw(1:2)) + (a - 1) * cw(3) y0 cw(3) - 0.15 rh - 0.3]);
            show_mod(ax, ex, mp.NF, mp.wNF, OBJC, CMAPD, CLM(a));
            if row == 1, title(ax, AREAS{a}, 'FontWeight', 'bold', 'FontSize', 8); end
        end
        % coverage per area
        for a = 1:3
            if ~isCov, continue; end
            cntM = CNTM{row, a}; cnt = cntM.N + cntM.F;
            ax = axes(fig, 'Units', 'centimeters', 'Position', [0.3 + sum(cw(1:2)) + (a - 1) * cw(3) y0 cw(3) - 0.15 rh - 0.3]);
            show_example(ax, ex, cnt, OBJC, HX, HY, CMAP, VMAX(a));
            anim = ex.objMask{1} | ex.objMask{2};
            pc = @(X) 100 * sum(X(anim) >= MIN_SITES) / sum(anim(:));
            COVTXT(row, a) = sprintf('%.0f / %.0f / %.0f', pc(cntM.N), pc(cntM.F), pc(cnt));
            if row == 1, title(ax, AREAS{a}, 'FontWeight', 'bold', 'FontSize', 8); end
        end
    end
    % colour keys (one scale per area column, shared by its rows)
    for a = 1:3
        ax = axes(fig, 'Units', 'centimeters', 'Position', [0.3 + sum(cw(1:2)) + (a - 1) * cw(3) + 0.6, H - top - nR * rh - 0.05, cw(3) - 1.4, 0.18]);
        if isCov
            image(ax, permute(CMAP, [3 1 2]));
            set(ax, 'XTick', [1 size(CMAP, 1)], 'XTickLabel', {'1', sprintf('%d', VMAX(a))}, 'YTick', [], 'FontSize', 6, 'TickLength', [0 0]);
            xlabel(ax, 'sites', 'FontSize', 6);
        else
            nc = size(CMAPD, 1); image(ax, permute(CMAPD, [3 1 2]));
            set(ax, 'XTick', [1 (nc + 1) / 2 nc], 'XTickLabel', {sprintf('%.2f', -CLM(a)), '0', sprintf('+%.2f', CLM(a))}, ...
                'YTick', [], 'FontSize', 6, 'TickLength', [0 0], 'XTickLabelRotation', 0);
            xlabel(ax, 'target - distractor', 'FontSize', 6);
        end
    end
    ax = axes(fig, 'Units', 'centimeters', 'Position', [0.3 0.05 W - 0.6 0.4], 'Visible', 'off');
    if isCov, l1 = 'Number of sites whose RF covers the point'; else, l1 = 'Late (200-500 ms) normMUA, target - distractor'; end
    text(ax, 0, 0.5, [l1 ', monkeys N + F, sites ' STX '.   Green dot = start, red dots = end points.'], ...
        'FontSize', 6.3, 'VerticalAlignment', 'middle', 'Interpreter', 'tex', 'Color', [.25 .25 .25]);
    PT = struct('grey', 'Grey background', 'city', 'City background', 'jungle', 'Jungle background');
    annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [0.3 H - 0.9 W - 0.6 0.8], 'String', ...
        sprintf('%s: %s', PT.(pool), WHAT{2 - isCov}), 'EdgeColor', 'none', 'FontSize', 10, 'FontWeight', 'bold');
    stem = 'coverage'; ksfx = ''; if ~isCov, stem = 'latemod'; if strcmp(KMODE, 'rf'), ksfx = '_rfk'; if KFRAC ~= 1, ksfx = sprintf('_rfk%.0f', 100 * KFRAC); end, end, end
    exportgraphics(fig, fullfile(FIG, sprintf('sameobj_%s_%s_%s%s.png', stem, pool, SEL, ksfx)), 'Resolution', 250);
    exportgraphics(fig, fullfile(FIG, sprintf('sameobj_%s_%s_%s%s.pdf', stem, pool, SEL, ksfx)), 'ContentType', 'vector');
    close(fig);
    if isCov
        fprintf('%s coverage (%% of animal area, N / F / N+F), rows = datasets + merged, cols V1 V4 IT:\n', pool);
        for row = 1:nR
            if row <= nK, nm = SETS{row}; else, nm = 'merged'; end
            fprintf('  %-20s %s\n', nm, strjoin(COVTXT(row, :), '   |   '));
        end
    else
        fprintf('%s late, N+F site means: target animal T-D / distractor animal D-T, rows = datasets + merged, cols V1 V4 IT; colour limits %s:\n', pool, mat2str(CLM));
        for row = 1:nR
            if row <= nK, nm = SETS{row}; else, nm = 'merged'; end
            fprintf('  %-20s %s\n', nm, strjoin(cellfun(@(e) sprintf('%+.3f / %+.3f', e.NFcls(e.cP), e.NFcls(3 - e.cP)), MEST(row, :), 'UniformOutput', false), '   |   '));
        end
    end
  end
end

%% ===================================================================
function draw_cues(ax, ex, full)
% the example picture's start point s (shared by both animals) and its two
% end points (target end on the attended animal, distractor end on the other).
% full = true (example picture): yellow start, green target end, purple distractor end;
% full = false (map panels): small markers (start filled, end points hollow)
if ex.tgtP, zT = ex.tEnd(1); zD = ex.tEnd(2); else, zT = ex.tEnd(2); zD = ex.tEnd(1); end
X = real([ex.cue zT zD]) - ex.x0; Y = ex.y0 - imag([ex.cue zT zD]);
if full
    plot(ax, X(2), Y(2), 'o', 'MarkerSize', 3.4, 'MarkerFaceColor', [0.85 0.1 0.1], 'MarkerEdgeColor', 'k', 'LineWidth', 0.3);
    plot(ax, X(3), Y(3), 'o', 'MarkerSize', 3.4, 'MarkerFaceColor', [0.85 0.1 0.1], 'MarkerEdgeColor', 'k', 'LineWidth', 0.3);
    plot(ax, X(1), Y(1), 'o', 'MarkerSize', 3.8, 'MarkerFaceColor', [0.1 0.75 0.2], 'MarkerEdgeColor', 'k', 'LineWidth', 0.4);
else
    plot(ax, X(2:3), Y(2:3), 'o', 'MarkerSize', 2.4, 'MarkerFaceColor', 'none', 'MarkerEdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.35);
    plot(ax, X(1), Y(1), 'o', 'MarkerSize', 2.4, 'MarkerFaceColor', [0.2 0.2 0.2], 'MarkerEdgeColor', 'none');
end
end

function z = transform(w, refl)
z = w; if refl, z = conj(w); end
end

function [Mp, Wt] = kernel_px(x, y, v, sd, sz)
% Gaussian-kernel mean of v at pixel positions (x = column, y = row) on a
% grid of size sz; Wt = summed kernel weight (peak 1 per observation)
h = ceil(3 * sd); szp = sz + 2 * h;
ci = round(x) + h; ri = round(y) + h;
ok = ci >= 1 & ci <= szp(2) & ri >= 1 & ri <= szp(1) & isfinite(v);
A = accumarray([ri(ok) ci(ok)], v(ok), szp); Nn = accumarray([ri(ok) ci(ok)], 1, szp);
k = exp(-0.5 * ((-h:h) / sd) .^ 2);
bl = @(X) conv2(conv2(X, k, 'same'), k', 'same');
Wt = bl(Nn); Mp = bl(A) ./ max(Wt, eps);
Wt = Wt(h + (1:sz(1)), h + (1:sz(2))); Mp = Mp(h + (1:sz(1)), h + (1:sz(2)));
end

function show_mod(ax, ex, Mp, al, OBJC, cmap, cl)
% modulation map over a light grey version of the example picture
g = mean(double(ex.img), 3) / 255; g = 0.55 + 0.45 * g;
rgb = repmat(g, 1, 1, 3);
C = ind2rgb(round(rescale(Mp, 1, size(cmap, 1), 'InputMin', -cl, 'InputMax', cl)), cmap);
anim = ex.objMask{1} | ex.objMask{2};
al = 0.92 * al .* anim;
rgb = (1 - al) .* rgb + al .* C;
image(ax, rgb); hold(ax, 'on');
for c = 1:2
    p = ex.poly{c};
    plot(ax, real(p([1:end 1])) - ex.x0, ex.y0 - imag(p([1:end 1])), '-', 'Color', OBJC(c, :), 'LineWidth', 0.6);
end
draw_cues(ax, ex, false);
axis(ax, 'image'); set(ax, 'XTick', [], 'YTick', [], 'Box', 'on', 'XColor', [.7 .7 .7], 'YColor', [.7 .7 .7]);
end

function cnt = add_sites(cnt, sid, cE, rE, ex, cl)
% add, per site, the union of its RF discs (clipped to animal cl) to cnt
[us, ~, si] = unique(sid);
[ny, nx] = size(cnt);
for q = 1:numel(us)
    m = false(ny, nx);
    for j = find(si == q)'
        x = real(cE(j)) - ex.x0; y = ex.y0 - imag(cE(j));          % crop pixel coordinates (row down)
        r = rE(j);
        c1 = max(1, floor(x - r)); c2 = min(nx, ceil(x + r)); r1 = max(1, floor(y - r)); r2 = min(ny, ceil(y + r));
        if c1 > c2 || r1 > r2, continue; end
        [XX, YY] = meshgrid(c1:c2, r1:r2);
        m(r1:r2, c1:c2) = m(r1:r2, c1:c2) | ((XX - x) .^ 2 + (YY - y) .^ 2 <= r ^ 2);
    end
    cnt = cnt + (m & ex.objMask{cl});
end
end

function show_example(ax, ex, cnt, OBJC, HX, HY, cmap, vmax)
I = ex.img;
if ~isempty(cnt)
    g = mean(double(I), 3) / 255; g = 0.55 + 0.45 * g;            % light grey version of the picture
    rgb = repmat(g, 1, 1, 3);
    has = cnt > 0;
    if any(has(:))
        v = min(1, (cnt(has) - 1) / max(vmax - 1, 1));
        idx = 1 + round(v * (size(cmap, 1) - 1));
        C = cmap(idx, :);
        for ch = 1:3, L = rgb(:, :, ch); L(has) = 0.15 * L(has) + 0.85 * C(:, ch); rgb(:, :, ch) = L; end
    end
    image(ax, rgb);
else
    image(ax, I);
end
hold(ax, 'on');
for cl = 1:2
    p = ex.poly{cl};
    plot(ax, real(p([1:end 1])) - ex.x0, ex.y0 - imag(p([1:end 1])), '-', 'Color', OBJC(cl, :), 'LineWidth', 0.6);
end
draw_cues(ax, ex, isempty(cnt));
axis(ax, 'image'); set(ax, 'XTick', [], 'YTick', [], 'Box', 'on', 'XColor', [.7 .7 .7], 'YColor', [.7 .7 .7]);
end

function ex = pick_example(M, tag, folder, BKSEL, OUT, CACHE, B, HX, HY)
ds = regexprep(tag, '_jungle$', '');
% choose a target = crocodile/monkey picture (fg 2) whose bitmap matches its geometry
C = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, ds)), 'T', 'info');
R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'trialStim');
T = C.T; st = R.stim; TPL = C.info.TPL;
keep = true(height(T), 1);
if isKey(BKSEL, tag)
    L_ = load(fullfile(CACHE, sprintf('bk_%s_%s.mat', M, ds)), 'AL8'); keep = L_.AL8(T.trial) == BKSEL(tag);
end
sd = [B '_stims' filesep 'monkey' M filesep folder filesep];
% candidate geometries: fg 2, unrefl. preferred, most trials
g = R.trialStim(keep); zz = T.z(keep);
cand = unique(g(st.fg(g) == 2));
nT = accumarray(g, 1, [height(st) 1]);
[~, o] = sortrows([double(st.cc(cand) ~= 1), -nT(cand)]); cand = cand(o);   % common start end first, then most trials
% background estimate: median of up to 15 bitmaps of the kept trials
zs = unique(zz); zs = zs(round(linspace(1, numel(zs), min(15, numel(zs)))));
S = [];
for z = zs(:)'
    f = sprintf('%s%03d.bmp', sd, z); if ~isfile(f), continue; end
    I = imread(f); if size(I, 3) == 1, I = repmat(I, 1, 1, 3); end
    S = cat(4, S, I);
end
bg = median(double(S), 4);
best = struct('iou', -1, 'sc', -1); nChecked = 0;
for q = 1:min(40, numel(cand))
    gi = cand(q);
    z = mode(zz(g == gi));
    f = sprintf('%s%03d.bmp', sd, z); if ~isfile(f), continue; end
    I = imread(f); if size(I, 3) == 1, I = repmat(I, 1, 1, 3); end
    nChecked = nChecked + 1;
    obj = max(abs(double(I) - bg), [], 3) > 25;
    [pP, pS] = polys(st, gi, TPL);
    mk = poly2mask(real(pP) + HX, HY - imag(pP), size(I, 1), size(I, 2)) | poly2mask(real(pS) + HX, HY - imag(pS), size(I, 1), size(I, 2));
    iou = sum(mk(:) & obj(:)) / sum(mk(:) | obj(:));
    sc = iou + 0.15 * (st.cc(gi) == 1);                  % prefer the common start end (cc = 1) when the bitmap match is good
    if sc > best.sc, best = struct('iou', iou, 'sc', sc, 'g', gi, 'z', z, 'I', I, 'pP', pP, 'pS', pS); end
    if iou > 0.9 && st.cc(gi) == 1, break; end
end
gi = best.g; cP = st.cls(gi); cS = 3 - cP;
% crop: both animals + margin
allp = [best.pP(:); best.pS(:)];
xr = [min(real(allp)) max(real(allp))]; yr = [min(imag(allp)) max(imag(allp))];
m = 0.12 * max(diff(xr), diff(yr));
x0 = floor(xr(1) - m); x1 = ceil(xr(2) + m); y1 = ceil(yr(2) + m); y0b = floor(yr(1) - m);
cols = max(1, x0 + HX):min(size(best.I, 2), x1 + HX); rows = max(1, HY - y1):min(size(best.I, 1), HY - y0b);
ex.img = best.I(rows, cols, :);
ex.x0 = cols(1) - 1 - HX; ex.y0 = HY - rows(1) + 1;              % screen x = col + x0; screen y = y0 - row
ex.z = best.z; ex.g = gi; ex.iou = best.iou; ex.nChecked = nChecked; ex.cP = cP;
% pose of each animal class in the example: screen = A * T(w) + Bp
ex.A = zeros(1, 2); ex.Bp = zeros(1, 2); ex.refl = false(1, 2); ex.poly = cell(1, 2);
ex.A(cP) = st.aP(gi); ex.Bp(cP) = st.bP(gi); ex.poly{cP} = best.pP;
ex.A(cS) = st.aS(gi); ex.Bp(cS) = st.bS(gi); ex.refl(cS) = st.refl(gi); ex.poly{cS} = best.pS;
ex.cue = st.aP(gi) * TPL(cP).cue(st.cc(gi)) + st.bP(gi);         % shared start point s (= cue(1) of the other animal)
ex.cueAll = zeros(2, 2);                                          % animal x template cue point, in the example's screen frame
for cl = 1:2, ex.cueAll(cl, :) = ex.A(cl) * transform(TPL(cl).cue(:).', ex.refl(cl)) + ex.Bp(cl); end
ex.U = [];
ex.cueS = [1 1]; ex.cueS(cP) = st.cc(gi);                        % template end of each animal at s
ex.tEnd = [ex.cueAll(cP, 3 - st.cc(gi)), ex.cueAll(cS, 2)];      % end points: [P animal, other animal]
ex.tgtP = st.fg(gi) == 2;                                         % fg 2: P animal on top = target
[ny, nx, ~] = size(ex.img); ex.objMask = cell(1, 2);
for cl = 1:2
    p = ex.poly{cl};
    ex.objMask{cl} = poly2mask(real(p) - ex.x0 + 0.5, ex.y0 - imag(p) + 0.5, ny, nx);
end
ex.objMask{cS} = ex.objMask{cS} & ~ex.objMask{cP};               % overlap: the animal on top (P, fg 2) is visible
end

function [pP, pS] = polys(st, gi, TPL)
cP = st.cls(gi); cS = 3 - cP;
pP = st.aP(gi) * TPL(cP).w + st.bP(gi);
if st.refl(gi), pS = st.aS(gi) * conj(TPL(cS).w) + st.bS(gi); else, pS = st.aS(gi) * TPL(cS).w + st.bS(gi); end
end
