%% sameobj_pool.m
% Pool the shapes datasets that show the SAME two animals (crocodile, monkey)
% on the SAME background at DIFFERENT positions, so that the RFs of all
% sites together cover the objects, and map the late attentional modulation
% (200-500 ms) on each animal for V1, V4 and IT; monkeys N, F and pooled
% (equal weight per monkey).
%
% Pools (intact animals, correct trials):
%   grey : comp_nat (RF on growth cone 2/4/6, random rotation) + nat_9pos4
%          (9 positions on an arc at GC 6). N nat_grid4 has no normMUA (not usable).
%   city : comp_back100 and comp_half intact, city trials only (ALLMAT col 8
%          = 2, make_randtab_shapes_back.m) + back_grid4 (RF on 35 GCs) +
%          back_grid_half_NEW1 (60-point screen grid).
%
% Observation = one site x one layout (layout = the same picture shown with
% each animal as the target). For a site whose RF lies on one animal,
% modulation = response with that animal as the target - with the other
% animal as the target, same picture, same site, 200-500 ms mean of normMUA,
% no baseline subtraction (interleaved conditions). Map location = RF
% position in that animal's template frame.
%
% RFs:
%   V1     : shapes RF files in the true frame (rf_frame_check.m: F y flipped,
%            true scale N 2022 0.75, 2024 0.85; grid_half: grid_rf_check.m
%            fit incl. per-array shifts and unlocalised arrays removed).
%   V4, IT : THINGS RF maps (all 1024 channels), mapped into each dataset's
%            true frame by a robust similarity fit of THINGS V1 centres onto
%            the V1 RFs above (same screen, same fixation).
% Region rules:
%   'strict'   (V1, V4): RF centre on the animal and RF disc not reaching the other animal
%   'dominant' (IT; RFs are object-sized): >= DOM_MIN of the RF disc on the
%              animal and at most 1/DOM_RATIO of that on the other animal;
%              location = centroid of the RF part on the animal.
% Site selection (per dataset), compared:
%   'lines' : SNR as for the lines data = max over (early 40-100 / late 200-500)
%             x (RF on crocodile / RF on monkey), pooled over attention conditions,
%             (response - spont) / s.d. of spont over trials; N > 0.7, F > 0.5
%   'day5'  : normMUA SNR (min over recording days) >= 5 (Paolo's rule)
%   'att'   : attention-modulated sites, lines rule p(T vs D) < 0.05 (sameobj_att_sites.m);
%             circular for the effect size, see sameobj_att_heldout.m
%   All: channels with spont s.d. > NOISE_MAX x the area median removed.
% Statistics: site = channel (one site mean over all its observations in the
% pool), mean over sites; 95% CI from a hierarchical bootstrap (trials
% resampled within each picture x condition, shared by all channels;
% channels resampled). Pooled N+F = mean of the two monkeys.
%
% Output: results/dataset_pooling/sameobj/
%   sameobj_maps_<pool>_<rule>.png   rows V1/V4/IT, columns N, F, N+F x crocodile/monkey
%   sameobj_summary_<pool>.png       late modulation per area, lines vs SNR>=5, per dataset
%   sameobj_<pool>.mat, sameobj_log.txt (console)
%
% Inputs (workspace, optional): POOLS_RUN, NBOOT, REBUILD, IT_RULE, V4_RULE,
%   KMODE / KFRAC (map kernel, sameobj_rf_kernel.m; default half the RF size, maps
%   get the suffix _rfk50), REDRAW (true = only redraw the maps from sameobj_<pool>.mat)

if ~exist('POOLS_RUN', 'var'), POOLS_RUN = {'grey', 'city'}; end
if ~exist('NBOOT', 'var'), NBOOT = 1000; end
if ~exist('REBUILD', 'var'), REBUILD = false; end
if ~exist('REDRAW', 'var'), REDRAW = false; end
if ~exist('KMODE', 'var'), KMODE = 'rf'; end      % 'rf' = one s.d. per area from the RF sizes (sameobj_rf_kernel.m) | 'fixed' = KERNEL template units
if ~exist('KFRAC', 'var'), KFRAC = 0.5; end       % kernel s.d. = KFRAC x RF-size s.d. (KMODE 'rf'); suffix _rfk (1) or _rfk<100*KFRAC>
if ~exist('V4_RULE', 'var'), V4_RULE = 'strict'; end
if ~exist('IT_RULE', 'var'), IT_RULE = 'dominant'; end
CFG.RULE = {'strict', V4_RULE, IT_RULE};
CFG.DOM_MIN = 0.25; CFG.DOM_RATIO = 3;
SNR_TH = struct('N', 0.7, 'F', 0.5); DAY_TH = 5; CFG.NOISE_MAX = 5;
RULES = {'lines', 'day5', 'att'}; RLAB = {'SNR lines (N>0.7, F>0.5)', 'SNR_{day} \geq 5', 'attention p < 0.05'}; nRu = numel(RULES);
AREAS = {'V1', 'V4', 'IT'};
KERNEL = [15 15 25]; MIN_W = 8;                 % map kernel s.d. (template units) per area
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
FIG = fullfile(OUT, 'sameobj'); CACHE = fullfile(FIG, 'cache');
if ~isfolder(CACHE), mkdir(CACHE); end
if strcmp(KMODE, 'rf')
    RFK = sameobj_rf_kernel(CACHE); KERNEL = KFRAC * RFK.sdTpl;   % template units (same in every pool)
    KSFX = '_rfk'; if KFRAC ~= 1, KSFX = sprintf('_rfk%.0f', 100 * KFRAC); end
else, KSFX = '';
end
fprintf('map kernel s.d. (%s) %s template units (V1/V4/IT)\n', KMODE, mat2str(KERNEL, 3));
CFG.OUT = OUT; CFG.CACHE = CACHE;
CFG.B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
CFG.RFF = struct('N', [ROOT 'data\data_mat_thick\THINGS_RF1s_N.mat'], 'F', [ROOT 'data\data_mat\THINGS_RF1s_F.mat']);
POOL.grey = {'comp_nat', 'nat_9pos4'};
POOL.city = {'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
POOL.jungle = {'comp_back100_jungle', 'comp_half_jungle'};          % same recordings, jungle trials (ALLMAT col 8 = 1)
DLAB = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1', 'comp_back100_jungle', 'comp_half_jungle'}, ...
    {'comp\_nat', '9pos', 'comp\_back100 (city)', 'comp\_half (city)', 'back\_grid4', 'grid\_half', 'comp\_back100 (jungle)', 'comp\_half (jungle)'});
CFG.BKSEL = containers.Map({'comp_back100', 'comp_half', 'comp_back100_jungle', 'comp_half_jungle'}, {2, 2, 1, 1});   % 1 = jungle, 2 = city
CFG.STEM.N = containers.Map({'comp_back100', 'comp_half'}, {'Shapes_comp_back100', 'Shapes_comp_half'});
CFG.STEM.F = containers.Map({'comp_back100', 'comp_half'}, {'comp_back100', 'comp_half'});
CFG.TRUEK.N = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4'}, ...
    {0.75, 0.85, 0.75, 0.75 * 28.93 / 25.86, 0.85});
CFG.TRUEK.F = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4'}, {0.85, 0.85, 0.85, 0.85, 0.85});
CFG.TRUESY = struct('N', 1, 'F', -1);
FRm = load(fullfile(OUT, 'grid_rf_frame.mat')); CFG.FR = FRm.FR;
CFG.CHR.N = {1:512, 513:768, 769:1024}; CFG.CHR.F = {1:512, 833:1024, 513:832};
[gx, gy] = meshgrid(linspace(-1, 1, 9)); in_ = gx .^ 2 + gy .^ 2 <= 1; CFG.DISC = gx(in_) + 1i * gy(in_);
cm = load([CFG.B '_code' filesep 'cmap_3d.mat']); CMAP = cm.cmap_3d;
CLS = {'Crocodile', 'Monkey'};
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');

for ip = 1:numel(POOLS_RUN)
    pool = POOLS_RUN{ip}; SETS = POOL.(pool); nK = numel(SETS);
    RES = struct(); OBS = struct();
    if REDRAW
        Sr = load(fullfile(FIG, sprintf('sameobj_%s.mat', pool)), 'RES', 'OBS', 'SETS'); assert(isequal(Sr.SETS, SETS));
        RES = Sr.RES; OBS = Sr.OBS; L_ = load(fullfile(CACHE, sprintf('obs_N_%s.mat', SETS{1})), 'Dk'); TPL = L_.Dk.TPL;
    else
    for M = 'NF'
        %% observations per dataset (cached)
        D = cell(1, nK);
        for k = 1:nK
            f = fullfile(CACHE, sprintf('obs_%s_%s.mat', M, SETS{k}));
            if REBUILD || ~isfile(f)
                Dk = build_obs(M, SETS{k}, CFG); save(f, 'Dk', '-v7.3');
            else
                L_ = load(f, 'Dk'); Dk = L_.Dk;
            end
            D{k} = Dk;
        end
        TPL = D{1}.TPL;
        for k = 2:nK
            for c = 1:2, assert(numel(D{k}.TPL(c).w) == numel(TPL(c).w) && max(abs(D{k}.TPL(c).w - TPL(c).w)) < 1e-6, 'templates differ'); end
        end

        %% concatenate observations; site selection per rule
        O = struct('k', [], 'ch', [], 'area', [], 'cls', [], 'w', [], 'm', [], 'mE', [], 'l2', [], 'l1', [], 'sg', [], 'pass', []);
        ATT = sameobj_att_sites(D);
        for k = 1:nK
            Dk = D{k}; ob = Dk.obs; s = Dk.site;
            pass = [s.snr(ob.site) >= SNR_TH.(M), s.snrDay(ob.site) >= DAY_TH, ATT.sig(s.ch(ob.site))] & ~s.noisy(ob.site);
            nR = size(Dk.L, 1); l2 = sub2ind([nR Dk.nS], s.row(ob.site), ob.g2); l1 = sub2ind([nR Dk.nS], s.row(ob.site), ob.g1);
            O.k = [O.k; k * ones(numel(ob.site), 1)]; O.ch = [O.ch; s.ch(ob.site)]; O.area = [O.area; s.area(ob.site)];
            O.cls = [O.cls; ob.cls]; O.w = [O.w; ob.w]; O.sg = [O.sg; ob.sg];
            O.m = [O.m; ob.sg .* (Dk.L(l2) - Dk.L(l1))]; O.mE = [O.mE; ob.sg .* (Dk.E(l2) - Dk.E(l1))];
            O.l2 = [O.l2; l2]; O.l1 = [O.l1; l1]; O.pass = [O.pass; pass];
        end
        OBS.(M) = O;
        %% groups: area x rule x (pooled, per dataset)
        [uch, ~, ci_] = unique(O.ch); nCh = numel(uch); nObs = numel(O.m);
        G = struct('a', {}, 'r', {}, 'k', {}, 'sel', {});
        for a = 1:3
            for r = 1:nRu
                for k = 0:nK
                    sel = O.area == a & O.pass(:, r) & (k == 0 | O.k == k);
                    G(end + 1) = struct('a', a, 'r', r, 'k', k, 'sel', sel); %#ok<SAGROW>
                end
            end
        end
        Gm = arrayfun(@(g) sparse(ci_(g.sel), find(g.sel), 1, nCh, nObs), G, 'UniformOutput', false);
        statFun = @(m, cw) cellfun(@(Gq) wmean(Gq, m, cw), Gm);
        est = statFun(O.m, ones(nCh, 1)); estE = statFun(O.mE, ones(nCh, 1));
        nSite = cellfun(@(Gq) full(sum(any(Gq, 2))), Gm); nOb = arrayfun(@(g) sum(g.sel), G);
        boot = nan(NBOOT, numel(G)); bootE = boot;
        rng(21 + double(M));
        t0 = tic;
        for b = 1:NBOOT
            mb = zeros(nObs, 1); me = mb;
            for k = 1:nK
                [Lb, Eb] = trial_resample(D{k});
                r_ = O.k == k;
                mb(r_) = O.sg(r_) .* (Lb(O.l2(r_)) - Lb(O.l1(r_))); me(r_) = O.sg(r_) .* (Eb(O.l2(r_)) - Eb(O.l1(r_)));
            end
            cw = accumarray(randi(nCh, nCh, 1), 1, [nCh 1]);
            boot(b, :) = statFun(mb, cw); bootE(b, :) = statFun(me, cw);
        end
        fprintf('%s %s bootstrap %d: %.0f s\n', pool, M, NBOOT, toc(t0));
        RES.(M) = struct('G', rmfield(G, 'sel'), 'est', est, 'estE', estE, 'boot', boot, 'bootE', bootE, 'nSite', nSite, 'nObs', nOb, ...
            'fit', {cellfun(@(d) d.fit, D, 'UniformOutput', false)}, 'nPairs', cellfun(@(d) d.nPairs, D), ...
            'nTrials', cellfun(@(d) d.nTrials, D));
    end
    RES.NF = struct('G', RES.N.G, 'est', (RES.N.est + RES.F.est) / 2, 'estE', (RES.N.estE + RES.F.estE) / 2, ...
        'boot', (RES.N.boot + RES.F.boot) / 2, 'bootE', (RES.N.bootE + RES.F.bootE) / 2, ...
        'nSite', RES.N.nSite + RES.F.nSite, 'nObs', RES.N.nObs + RES.F.nObs);
    end

    %% table
    MKS = {'N', 'F', 'NF'};
    fprintf('\n===== pool %s: %s =====\n', pool, strjoin(SETS, ', '));
    for M = 'NF'
        fprintf('monkey %s: layouts %s, trials %s\n', M, mat2str(RES.(M).nPairs), mat2str(RES.(M).nTrials));
        for k = 1:nK, fprintf('   %-20s THINGS->V1 fit: %s\n', SETS{k}, RES.(M).fit{k}); end
    end
    fprintf('target - not target, 200-500 ms, site means [95%% CI]; 40-100 ms check; z = est / bootstrap s.d.\n');
    for a = 1:3
        for r = 1:nRu
            for im = 1:3
                X = RES.(MKS{im});
                q = find([X.G.a] == a & [X.G.r] == r & [X.G.k] == 0);
                ci = prctile(X.boot(:, q), [2.5 97.5]); ciE = prctile(X.bootE(:, q), [2.5 97.5]);
                fprintf('  %-3s %-5s %-3s  %+.3f [%+.3f %+.3f]  z %5.1f  width %.3f | early %+.3f [%+.3f %+.3f] | %4d sites %6d obs\n', ...
                    AREAS{a}, RULES{r}, MKS{im}, X.est(q), ci, X.est(q) / std(X.boot(:, q), 'omitnan'), diff(ci), X.estE(q), ciE, X.nSite(q), X.nObs(q));
            end
        end
    end

    %% maps: one figure per rule, rows = areas, columns = N, F, N+F x animal
    COV = nan(3, nRu, 3, 2);                          % area x rule x monkey x animal: % of the animal covered
    for r = 1:nRu
        fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 30 9.2], 'Visible', 'off');
        tl = tiledlayout(fig, 3, 6, 'TileSpacing', 'compact', 'Padding', 'compact');
        for a = 1:3
            GE = cell(1, 2);
            for c = 1:2, GE{c} = grid_for(TPL(c), 2); end
            MP = cell(3, 2); AL = MP;
            for c = 1:2
                acc = cell(1, 2);
                for im = 1:2
                    O = OBS.(MKS{im}); s = O.area == a & O.pass(:, r) & O.cls == c;
                    [Mp, Wt, Sw] = kernel_map(GE{c}, O.w(s), O.m(s), KERNEL(a));
                    MP{im, c} = Mp; AL{im, c} = min(1, Wt / MIN_W) .* GE{c}.mask; acc{im} = {Sw, Wt};
                end
                % N+F: each monkey's map, averaged where both exist; weights = coverage per monkey
                wN = min(1, acc{1}{2} / MIN_W); wF = min(1, acc{2}{2} / MIN_W);
                MP{3, c} = (wN .* MP{1, c} + wF .* MP{2, c}) ./ max(wN + wF, eps);
                AL{3, c} = max(AL{1, c}, AL{2, c});
            end
            vals = cellfun(@(m, al) m(al > 0.5), MP, AL, 'UniformOutput', false); vals = vertcat(vals{:});
            CL = max(0.06, 0.02 * ceil(prctile(abs(vals), 95) / 0.02));
            for im = 1:3
                for c = 1:2
                    ax = nexttile(tl, (a - 1) * 6 + (im - 1) * 2 + c);
                    draw_map(ax, GE{c}, MP{im, c}, AL{im, c}, CMAP, CL);
                    cv = 100 * sum(AL{im, c}(:) >= 0.5) / sum(GE{c}.mask(:)); COV(a, r, im, c) = cv;
                    q = find([RES.(MKS{im}).G.a] == a & [RES.(MKS{im}).G.r] == r & [RES.(MKS{im}).G.k] == 0);
                    title(ax, sprintf('%s %s, %s: %.0f%% covered', AREAS{a}, strrep(MKS{im}, 'NF', 'N+F'), CLS{c}, cv), ...
                        'FontWeight', 'normal', 'FontSize', 7, 'Visible', 'on');
                    if c == 1
                        text(ax, 0.02, -0.04, sprintf('%d sites, %+.3f', RES.(MKS{im}).nSite(q), RES.(MKS{im}).est(q)), ...
                            'Units', 'normalized', 'FontSize', 6, 'VerticalAlignment', 'top');
                    end
                end
            end
            cb = colorbar(ax); cb.FontSize = 6; cb.Ticks = [-CL 0 CL]; cb.Label.String = sprintf('%s target - not', AREAS{a}); cb.Label.FontSize = 6;
        end
        title(tl, {sprintf('Pool %s (%s)', pool, strjoin(cellfun(@(s) DLAB(s), SETS, 'UniformOutput', false), ' + ')), ...
            sprintf('late (200-500 ms) modulation on each animal, %s; N+F = mean of the monkey maps', RLAB{r})}, 'FontSize', 8);
        exportgraphics(fig, fullfile(FIG, sprintf('sameobj_maps_%s_%s%s.png', pool, RULES{r}, KSFX)), 'Resolution', 220); close(fig);
    end

    if REDRAW, continue; end

    %% summary: per area, N / F / N+F, both SNR rules; per dataset below
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 20 11], 'Visible', 'off', ...
        'DefaultAxesFontSize', 7, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
    RC = [0.10 0.45 0.25; 0.55 0.55 0.55; 0.85 0.45 0.10];
    for a = 1:3
        ax = subplot(2, 3, a); hold(ax, 'on');
        for im = 1:3
            X = RES.(MKS{im});
            for r = 1:nRu
                q = find([X.G.a] == a & [X.G.r] == r & [X.G.k] == 0);
                ci = prctile(X.boot(:, q), [2.5 97.5]); x = im + (r - (nRu + 1) / 2) * 0.24;
                plot(ax, [x x], ci, '-', 'Color', RC(r, :), 'LineWidth', 1.2);
                plot(ax, x, X.est(q), 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', RC(r, :), 'MarkerEdgeColor', 'w');
                text(ax, x, ci(2), sprintf('%d', X.nSite(q)), 'FontSize', 5.5, 'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'bottom', 'Color', RC(r, :));
            end
        end
        yline(ax, 0, 'Color', [.78 .78 .78]);
        set(ax, 'XTick', 1:3, 'XTickLabel', {'N', 'F', 'N+F'}, 'XLim', [0.4 3.6]);
        ylabel(ax, 'Target - not, 200-500 ms'); title(ax, sprintf('%s (%s rule)', AREAS{a}, CFG.RULE{a}), 'FontWeight', 'normal');
        if a == 1
            h1 = plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', RC(1, :), 'MarkerEdgeColor', 'w');
            h2 = plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', RC(2, :), 'MarkerEdgeColor', 'w');
            h3 = plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', RC(3, :), 'MarkerEdgeColor', 'w');
            legend(ax, [h1 h2 h3], RLAB, 'Box', 'off', 'Location', 'southoutside', 'FontSize', 6);
        end
        ax = subplot(2, 3, 3 + a); hold(ax, 'on');
        for im = 1:2
            X = RES.(MKS{im});
            for k = 1:nK
                for r = 1:nRu
                    q = find([X.G.a] == a & [X.G.r] == r & [X.G.k] == k);
                    if X.nSite(q) == 0, continue; end
                    ci = prctile(X.boot(:, q), [2.5 97.5]); x = (im - 1) * (nK + 1) + k + (r - (nRu + 1) / 2) * 0.24;
                    plot(ax, [x x], ci, '-', 'Color', RC(r, :), 'LineWidth', 0.9);
                    plot(ax, x, X.est(q), 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', RC(r, :), 'MarkerEdgeColor', 'w');
                end
            end
        end
        yline(ax, 0, 'Color', [.78 .78 .78]);
        lab = cellfun(@(s) DLAB(s), SETS, 'UniformOutput', false);
        set(ax, 'XTick', [1:nK, nK + 1 + (1:nK)], 'XTickLabel', [strcat('N:', lab), strcat('F:', lab)], 'XLim', [0.4 2 * nK + 1.6]);
        xtickangle(ax, 45); ylabel(ax, 'Per dataset');
    end
    sgtitle(fig, sprintf('Pool %s: late attentional modulation on the animal in the RF (site means, 95%% CI: trials + sites resampled; numbers = sites)', pool), 'FontSize', 8);
    exportgraphics(fig, fullfile(FIG, sprintf('sameobj_summary_%s.png', pool)), 'Resolution', 250); close(fig);

    save(fullfile(FIG, sprintf('sameobj_%s.mat', pool)), 'RES', 'OBS', 'COV', 'SETS', 'AREAS', 'RULES', 'CFG', 'SNR_TH', 'DAY_TH', 'NBOOT', 'KERNEL', '-v7.3');
    fprintf('coverage (%% of the animal with map opacity >= 0.5, kernel weight >= %g), [N F N+F] per rule:\n', MIN_W / 2);
    for a = 1:3
        for r = 1:nRu
            fprintf('  %s %-5s crocodile %s  monkey %s\n', AREAS{a}, RULES{r}, mat2str(round(squeeze(COV(a, r, :, 1))')), mat2str(round(squeeze(COV(a, r, :, 2))')));
        end
    end
end

%% ===================================================================
function D = build_obs(M, tag, CFG)
ds = regexprep(tag, '_jungle$', '');                 % recording; tag selects the background
% sites (V1, V4, IT) with true-frame RFs, observations (site x layout x
% animal under the RF), geometry means of the kept trials, SNR per site
OUT = CFG.OUT;
C = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, ds)), 'T', 'site', 'info');
R1 = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'trialStim', 'Wlate', 'Wearly', 'Wbase', 'SNR_day');
R2 = load(fullfile(OUT, sprintf('resp_%s_%s_hi.mat', M, ds)), 'trialStim', 'Wlate', 'Wearly', 'Wbase', 'SNR_day', 'chans');
assert(isequal(R1.trialStim, R2.trialStim) && all(R2.chans(:)' == 513:1024));
Wl = [R1.Wlate; R2.Wlate]; We = [R1.Wearly; R2.Wearly]; Wb = [R1.Wbase; R2.Wbase];
snrDay = [R1.SNR_day(:); R2.SNR_day(:)];
st = R1.stim; nS = height(st); TPL = C.info.TPL;
% trials: background selection
kt = true(numel(R1.trialStim), 1);
if isKey(CFG.BKSEL, tag)
    bkf = fullfile(CFG.CACHE, sprintf('bk_%s_%s.mat', M, ds));
    if isfile(bkf), L_ = load(bkf); AL8 = L_.AL8;
    else
        mt = matfile([CFG.B 'monkey' M filesep 'ObjAtt_' CFG.STEM.(M)(ds) '_MUA_trials.mat']); AM = mt.ALLMAT; AL8 = AM(:, 8);
        save(bkf, 'AL8');
    end
    kt = AL8(C.T.trial) == CFG.BKSEL(tag);
    fprintf('%s %s: %d of %d trials with background %d\n', M, tag, sum(kt), numel(kt), CFG.BKSEL(tag));
end
ts = R1.trialStim(kt); nk = numel(ts);
cnt = accumarray(ts, 1, [nS 1]);
Avg = sparse(ts, 1:nk, 1 ./ cnt(ts), nS, nk);
% layouts: fg 2 paired with fg 1 of the same picture
key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
i2 = find(st.fg == 2 & cnt > 0); i1 = find(st.fg == 1 & cnt > 0);
[f, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f), i1(loc(f))]; nP = size(pairs, 1);

%% sites
% V1: shapes RF files, true frame
s = C.site; raw = s.c / C.info.k; rr = abs(s.r / C.info.k);
if strcmp(ds, 'back_grid_half_NEW1')
    fr = CFG.FR.(M); [ia, ja] = ismember(s.array, fr.arrays);
    keepA = ia & fr.keep(max(ja, 1))'; sh = zeros(height(s), 1); sh(ia) = fr.shift(ja(ia));
    c1 = fr.k * (real(raw) + 1i * fr.sy * imag(raw)) + sh; r1 = fr.k * rr; c1(~keepA) = NaN;
else
    kT = CFG.TRUEK.(M)(ds); c1 = kT * (real(raw) + 1i * CFG.TRUESY.(M) * imag(raw)); r1 = kT * rr;
end
okV1 = isfinite(c1) & ismember(s.ch, CFG.CHR.(M){1});
site = table(s.ch(okV1), ones(sum(okV1), 1), c1(okV1), r1(okV1), 'VariableNames', {'ch', 'area', 'c', 'r'});
% V4, IT: THINGS maps -> this frame (robust similarity fit on V1)
T = load(CFG.RFF.(M));
cth = double(T.all_centrex(:)) + 1i * double(T.all_centrey(:)); sth = (double(T.all_szx(:)) + double(T.all_szy(:))) / 2;
q = double(T.all_test_corr(:)); qok = isnan(q) | q >= 0.3;
valid = isfinite(cth) & abs(cth) < 1000 & isfinite(sth) & sth > 0 & qok;
fitOk = valid(site.ch) & snrDay(site.ch) >= 2;
x = cth(site.ch(fitOk)); y = site.c(fitOk);
A = [x ones(numel(x), 1)]; p = A \ y; w = true(numel(x), 1);
for it = 1:5, res = abs(A * p - y); w = res <= 2.5 * median(res); p = A(w, :) \ y(w); end
res = abs(A * p - y); fitR = corr([real(A(w, :) * p); imag(A(w, :) * p)], [real(y(w)); imag(y(w))]);
fitTxt = sprintf('n %d (%d kept), scale %.3f, rot %.1f deg, r %.3f, median residual %.1f px (V1 RF radius %.1f)', numel(x), sum(w), ...
    abs(p(1)), angle(p(1)) * 180 / pi, fitR, median(res(w)), median(site.r));
fprintf('%s %s THINGS fit: %s\n', M, ds, fitTxt);
for a = 2:3
    ch = CFG.CHR.(M){a}(:); ch = ch(valid(ch));
    site = [site; table(ch, a * ones(numel(ch), 1), p(1) * cth(ch) + p(2), abs(p(1)) * sth(ch) / 2, ...
        'VariableNames', {'ch', 'area', 'c', 'r'})]; %#ok<AGROW>
end
nSite = height(site);

%% observations
Dp = site.c + site.r .* CFG.DISC.';                         % nSite x nD screen points
ob = struct('site', [], 'j', [], 'g2', [], 'g1', [], 'cls', [], 'sg', [], 'w', [], 'fOwn', [], 'fOth', []);
for j = 1:nP
    g2 = pairs(j, 1); g1 = pairs(j, 2);
    cP = st.cls(g2); cS = 3 - cP;
    pP = st.aP(g2) * TPL(cP).w + st.bP(g2);
    if st.refl(g2), pS = st.aS(g2) * conj(TPL(cS).w) + st.bS(g2); else, pS = st.aS(g2) * TPL(cS).w + st.bS(g2); end
    inP = reshape(inpolygon(real(Dp(:)), imag(Dp(:)), real(pP), imag(pP)), size(Dp));
    inS = reshape(inpolygon(real(Dp(:)), imag(Dp(:)), real(pS), imag(pS)), size(Dp));
    onP = inpolygon(real(site.c), imag(site.c), real(pP), imag(pP));
    onS = inpolygon(real(site.c), imag(site.c), real(pS), imag(pS));
    oP = inP & ~inS; oS = inS & ~inP;
    fP = mean(oP, 2); fS = mean(oS, 2);
    for role = 1:2
        if role == 1, own = onP & ~onS; tO = any(inS, 2); fo = fP; fx = fS; oo = oP; cl = cP; sg = 1;
        else,         own = onS & ~onP; tO = any(inP, 2); fo = fS; fx = fP; oo = oS; cl = cS; sg = -1; end
        rule = CFG.RULE(site.area);
        isStrict = strcmp(rule(:), 'strict');
        sel = (isStrict & own & ~tO) | (~isStrict & fo >= CFG.DOM_MIN & fx <= fo / CFG.DOM_RATIO);
        sel = find(sel);
        if isempty(sel), continue; end
        loc = site.c(sel);                                   % strict: RF centre; dominant: centroid of the own part
        dm = ~isStrict(sel);
        if any(dm)
            P = Dp(sel(dm), :); Ow = oo(sel(dm), :);
            loc(dm) = sum(P .* Ow, 2) ./ sum(Ow, 2);
        end
        if role == 1, wv = (loc - st.bP(g2)) / st.aP(g2);
        else, wv = (loc - st.bS(g2)) / st.aS(g2); if st.refl(g2), wv = conj(wv); end
        end
        n = numel(sel);
        ob.site = [ob.site; sel]; ob.j = [ob.j; j * ones(n, 1)]; ob.g2 = [ob.g2; g2 * ones(n, 1)]; ob.g1 = [ob.g1; g1 * ones(n, 1)];
        ob.cls = [ob.cls; cl * ones(n, 1)]; ob.sg = [ob.sg; sg * ones(n, 1)]; ob.w = [ob.w; wv];
        ob.fOwn = [ob.fOwn; fo(sel)]; ob.fOth = [ob.fOth; fx(sel)];
    end
end

%% geometry means (rows = channels of the sites)
[uch, ~, site.row] = unique(site.ch);
D.Wl = single(Wl(uch, kt)); D.We = single(We(uch, kt));
D.L = double(D.Wl) * Avg'; D.E = double(D.We) * Avg';
Bsp = double(Wb(uch, kt)); muS = mean(Bsp, 2); sdS = std(Bsp, 0, 2);
%% SNR as for the lines data, per site: max over early/late x animal under the RF (both attention conditions)
snr4 = nan(nSite, 4);
n2 = cnt(ob.g2); n1 = cnt(ob.g1);
for o = 1:2
    for e = 1:2
        if e == 1, X = D.E; else, X = D.L; end
        r_ = ob.cls == o;
        if ~any(r_), continue; end
        rw = site.row(ob.site(r_));
        v = X(sub2ind(size(X), rw, ob.g2(r_))) .* n2(r_) + X(sub2ind(size(X), rw, ob.g1(r_))) .* n1(r_);
        num = accumarray(ob.site(r_), v, [nSite 1]); den = accumarray(ob.site(r_), n2(r_) + n1(r_), [nSite 1]);
        vm = num ./ den; vm(den == 0) = NaN;
        snr4(:, 2 * (o - 1) + e) = (vm - muS(site.row)) ./ sdS(site.row);
    end
end
site.snr = max(snr4, [], 2, 'omitnan'); site.snr(all(isnan(snr4), 2)) = -Inf;
site.snrDay = snrDay(site.ch);
site.noisy = false(nSite, 1);
for a = 1:3
    r_ = site.area == a; sd_ = sdS(site.row(r_));
    site.noisy(r_) = sd_ > CFG.NOISE_MAX * median(sd_, 'omitnan');
end
for a = 1:3
    r_ = site.area == a; inObs = ismember(find(r_), ob.site);
    fprintf('   %s: %d sites with RF, %d with observations, obs %d; lines-SNR >= 0.5 %d, SNRday>=5 pass %d, noisy %d\n', ...
        num2str(a), sum(r_), sum(inObs), sum(site.area(ob.site) == a), sum(site.snr(r_) >= 0.5), sum(site.snrDay(r_) >= 5), sum(site.noisy(r_)));
end
D.site = site; D.obs = ob; D.ts = ts; D.nS = nS; D.cnt = cnt; D.TPL = TPL; D.fit = fitTxt; D.fitP = p;
D.nPairs = nP; D.nTrials = nk; D.snr4 = snr4;
end

function [L, E] = trial_resample(D)
% resample trials within each picture x condition; the same draw for every channel
ids = D.ts(:); nt = numel(ids); nS = D.nS;
cnt = D.cnt;
[sid, ord] = sort(ids);
starts = zeros(nS, 1); starts(sid(end:-1:1)) = nt:-1:1;
draw = ord(starts(sid) - 1 + ceil(rand(nt, 1) .* cnt(sid)));
Gs = sparse(sid, 1:nt, 1 ./ cnt(sid), nS, nt);
L = double(D.Wl(:, draw)) * Gs.'; E = double(D.We(:, draw)) * Gs.';
end

function s = wmean(G, m, cw)
cnt = full(sum(G, 2)); has = cnt > 0;
if ~any(has), s = NaN; return; end
sm = full(G * m) ./ max(cnt, 1);
s = sum(cw(has) .* sm(has)) / sum(cw(has));
end

function GE = grid_for(TP, PIX)
w = TP.w;
bx = [min(real(w)) max(real(w))]; by = [min(imag(w)) max(imag(w))];
GE.xv = (bx(1) - 0.04 * diff(bx)):PIX:(bx(2) + 0.04 * diff(bx));
GE.yv = (by(1) - 0.08 * diff(by)):PIX:(by(2) + 0.08 * diff(by));
[XX, YY] = meshgrid(GE.xv, GE.yv);
GE.mask = inpolygon(XX, YY, real(w), imag(w)); GE.w = w; GE.cue = TP.cue; GE.pix = PIX;
end

function [Mp, Wt, Sw] = kernel_map(GE, w, v, sd)
sz = [numel(GE.yv) numel(GE.xv)];
ci = round((real(w) - GE.xv(1)) / GE.pix) + 1; ri = round((imag(w) - GE.yv(1)) / GE.pix) + 1;
ok = ci >= 1 & ci <= sz(2) & ri >= 1 & ri <= sz(1) & isfinite(v);
A = accumarray([ri(ok) ci(ok)], v(ok), sz); Nn = accumarray([ri(ok) ci(ok)], 1, sz);
h = ceil(3 * sd / GE.pix); k = exp(-0.5 * ((-h:h) * GE.pix / sd) .^ 2);
bl = @(X) conv2(conv2(X, k, 'same'), k', 'same');
Wt = bl(Nn); Sw = bl(A); Mp = Sw ./ max(Wt, eps);
end

function draw_map(ax, GE, Mp, alpha, cmap, cl)
image(ax, GE.xv, GE.yv, ind2rgb(round(rescale(Mp, 1, size(cmap, 1), 'InputMin', -cl, 'InputMax', cl)), cmap), 'AlphaData', alpha);
hold(ax, 'on');
plot(ax, real(GE.w([1:end 1])), imag(GE.w([1:end 1])), 'Color', [.25 .25 .25], 'LineWidth', 0.5);
set(ax, 'YDir', 'normal', 'DataAspectRatio', [1 1 1], 'Visible', 'off', 'Color', 'none');
colormap(ax, cmap); clim(ax, [-cl cl]);
end
