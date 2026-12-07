%% it_v4_similarity.m
% Are IT RFs on arrays closer to V4 more similar to V4 RFs than those further
% away? Reference V4 = the one array that is V4 in every area assignment:
%   N array 11 (Blackrock sheet: A11 V4; A9 A10 A12 IT/V4; A13-16 IT)
%   F array 16 (handwritten table "V4 -> 16"; code split also calls 14-15 V4)
% Test sites = every other array in 9-16.
%
% Two independent similarity measures per test site:
%  (1) RF fits (THINGS_RF1s, via it_profile.mat):
%      overlapV4  = Bhattacharyya coefficient of the site's RF with the best-
%                   matching reference V4 RF (isotropic Gaussians, sigma =
%                   size/2; 1 = identical RF, 0 = no overlap)
%      sizeRatio  = log2(RF size / size of a reference V4 RF at the same
%                   eccentricity), from a linear size-eccentricity fit to the
%                   reference V4 sites (0 = V4-sized)
%  (2) shapes responses (resp_<M>_<set>_hi.mat, 8 sets, objects at many
%      positions = an independent spatial probe, no THINGS fit involved):
%      per-stimulus response profile (window WIN, baseline subtracted),
%      z-scored per set and concatenated; similarity with each reference V4
%      site = Pearson r corrected for both sites' split-half reliability
%      (odd/even trials, Spearman-Brown); respSim = median over the 5
%      reference sites with the nearest RF centres (selection by RF, not by
%      response, so no max bias).
%  Array x array similarity matrix of the response profiles (ceiling-
%      corrected, median over site pairs).
% Distance from V4: N = photo distance from A11 in array widths
% (it_map_N.mat); F has no array map -> arrays ordered by visual onset latency.
% Output: results/dataset_pooling/it_profile/it_v4_sim_<M>.png, it_v4_sim.mat
%
% Inputs (workspace, optional): MONKEYS, WIN ('early' 40-100 | 'late'
%   200-500 | 'both'), REL_TH (split-half reliability, default 0.3), SNR_TH

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('WIN', 'var'), WIN = 'early'; end
if ~exist('REL_TH', 'var'), REL_TH = 0.3; end
if ~exist('REL_MAT', 'var'), REL_MAT = 0.5; end
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
FIG = fullfile(OUT, 'it_profile');
L = load(fullfile(FIG, 'it_profile.mat')); if ~exist('SNR_TH', 'var'), SNR_TH = L.SNR_TH; end
MAPN = load(fullfile(FIG, 'it_map_N.mat'));
REF = struct('N', 11, 'F', 16);
SETS = {'comp4', 'comp_nat', 'comp_text', 'comp_back100', 'comp_half', 'nat_9pos4', 'back_grid4', 'back_grid_half_NEW1'};
REGN = {'V1/V2','V1/V2','V1','V1','V1','V1','V1','V1','IT/V4','IT/V4','V4','IT/V4','IT','IT','IT','IT'};
REGF = {'V1','V1','V1','V1','V1','V1','V1','V1','IT','IT','IT','IT','IT','IT/V4','IT/V4','V4'};   % 14-15: V4 in code split, IT in table
COL = struct('V4', [0.10 0.55 0.95], 'IT_V4', [0.15 0.70 0.30], 'IT', [0.85 0.40 0.10]);
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
SIM = struct();

for M = MONKEYS
    P = L.PROF.(M); ref = REF.(M); arrs = 9:16; test = setdiff(arrs, ref);
    if M == 'N', REG = REGN; else, REG = REGF; end
    hi = (513:1024)';                                              % channels in the _hi caches

    %% (1) RF-fit similarity
    r0 = find(P.arr == ref & P.rfok);
    eccR = abs(P.c(r0)); szR = P.sz(r0);
    bfit = [ones(numel(r0), 1) eccR] \ szR;                        % V4 size = b1 + b2 * ecc
    overlapV4 = nan(1024, 1); sizeRatio = nan(1024, 1); nearV4 = cell(1024, 1);
    for i = find(ismember(P.arr, arrs) & P.rfok)'
        s1 = P.sz(i) / 2; s2 = szR / 2; d = abs(P.c(i) - P.c(r0));
        bc = 2 * s1 * s2 ./ (s1 ^ 2 + s2 .^ 2) .* exp(-d .^ 2 ./ (4 * (s1 ^ 2 + s2 .^ 2)));
        bc(r0 == i) = NaN;
        overlapV4(i) = max(bc);
        sizeRatio(i) = log2(P.sz(i) / max(bfit(1) + bfit(2) * abs(P.c(i)), 0.3));
        [~, o] = sort(d); o(r0(o) == i) = []; nearV4{i} = r0(o(1:min(5, end)));
    end

    %% (2) response profiles from the shapes caches (odd / even trial halves)
    Xa = []; Xo = []; Xe = [];
    for k = 1:numel(SETS)
        f = fullfile(OUT, sprintf('resp_%s_%s_hi.mat', M, SETS{k}));
        if ~isfile(f), fprintf('  %s missing\n', f); continue; end
        R = load(f, 'trialStim', 'Wearly', 'Wlate', 'Wbase', 'chans');
        assert(isequal(R.chans(:), hi));
        switch WIN
            case 'early', W = double(R.Wearly) - double(R.Wbase);
            case 'late',  W = double(R.Wlate) - double(R.Wbase);
            case 'both',  W = (double(R.Wearly) + double(R.Wlate)) / 2 - double(R.Wbase);
        end
        ts = R.trialStim(:); nS = max(ts);
        % alternate trials within each stimulus
        ordInStim = zeros(size(ts)); cnt = zeros(nS, 1);
        for t = 1:numel(ts), cnt(ts(t)) = cnt(ts(t)) + 1; ordInStim(t) = cnt(ts(t)); end
        keep = cnt(ts) >= 2; odd = keep & mod(ordInStim, 2) == 1; evn = keep & mod(ordInStim, 2) == 0;
        okS = find(cnt >= 2);
        mA = stim_mean(W, ts, keep, nS); mO = stim_mean(W, ts, odd, nS); mE = stim_mean(W, ts, evn, nS);
        mA = mA(:, okS); mO = mO(:, okS); mE = mE(:, okS);
        mu = mean(mA, 2); sd = std(mA, 0, 2); sd(sd == 0) = NaN;    % z-score per set (scale from the full mean)
        Xa = [Xa, (mA - mu) ./ sd]; Xo = [Xo, (mO - mu) ./ sd]; Xe = [Xe, (mE - mu) ./ sd]; %#ok<AGROW>
        fprintf('  %s %s: %d stimuli, %d trials\n', M, SETS{k}, numel(okS), sum(keep));
    end
    rh = rowcorr(Xo, Xe); rel = 2 * rh ./ (1 + rh);                % Spearman-Brown split-half reliability
    REL = nan(1024, 1); REL(hi) = rel;
    okR = false(1024, 1); okR(hi) = rel >= REL_TH;
    C = corr(Xa'); Cc = C ./ sqrt(max(rel, 0.01) * max(rel, 0.01)');  % ceiling-corrected r between all _hi sites
    respSim = nan(1024, 1); respSimAll = nan(1024, 1);
    refR = r0(okR(r0));
    for i = find(ismember(P.arr, arrs) & okR)'
        ii = i - 512;
        nv = nearV4{i}; if isempty(nv), nv = refR; end
        nv = nv(okR(nv) & nv ~= i);
        if ~isempty(nv), respSim(i) = median(Cc(ii, nv - 512)); end
        rr = refR(refR ~= i); if ~isempty(rr), respSimAll(i) = median(Cc(ii, rr - 512)); end
    end
    % array x array matrix (median ceiling-corrected r over site pairs; stricter reliability so the
    % correction does not overshoot; display capped at 1)
    AM = nan(numel(arrs)); nA = zeros(numel(arrs), 1);
    for a = 1:numel(arrs)
        sa = find(P.arr == arrs(a) & REL >= REL_MAT) - 512; nA(a) = numel(sa);
        for b = 1:numel(arrs)
            sb = find(P.arr == arrs(b) & REL >= REL_MAT) - 512;
            if numel(sa) < 3 || numel(sb) < 3, continue; end
            v = Cc(sa, sb); if a == b, v = v(triu(true(numel(sa)), 1)); end
            AM(a, b) = median(v(:), 'omitnan');
        end
    end

    %% distance from V4
    if M == 'N'
        POS = MAPN.POS; dist = abs((POS(:, 1) - POS(ref, 1)) + 1i * (POS(:, 2) - POS(ref, 2))) / 110;
        xlab = 'Distance from A11 (array widths)';
    else
        dist = nan(16, 1);
        for a = arrs, dist(a) = median(P.lat(P.arr == a & P.snr >= SNR_TH), 'omitnan'); end
        xlab = 'Array onset latency (ms; no map for F)';
    end
    dS = nan(1024, 1); dS(ismember(P.arr, arrs)) = dist(P.arr(ismember(P.arr, arrs)));

    %% per-array table + site-level statistics
    T = table();
    for a = arrs
        s = P.arr == a;
        T = [T; table(a, string(REG{a}), dist(a), sum(s & P.rfok), median(P.sz(s & P.rfok)), median(overlapV4(s), 'omitnan'), ...
            median(sizeRatio(s), 'omitnan'), sum(s & okR), median(REL(s), 'omitnan'), median(respSim(s), 'omitnan'), ...
            median(respSimAll(s), 'omitnan'), 'VariableNames', {'array', 'region', 'dist', 'nRF', 'rfSize', 'overlapV4', ...
            'sizeRatio', 'nResp', 'reliab', 'respSim', 'respSimAll'})]; %#ok<AGROW>
    end
    fprintf('\nmonkey %s, reference V4 array %d (window %s, reliability >= %.2f)\n', M, ref, WIN, REL_TH);
    disp(T);
    ts_ = ismember(P.arr, test);
    ST = struct();
    VV = {'overlapV4', overlapV4, ts_ & P.rfok; 'sizeRatio', sizeRatio, ts_ & P.rfok; ...
          'respSim', respSim, ts_ & okR & isfinite(respSim); 'reliab', REL, ts_ & isfinite(REL)};
    for v = 1:size(VV, 1)
        s = VV{v, 3} & isfinite(VV{v, 2});
        [r, p] = corr(dS(s), VV{v, 2}(s), 'type', 'Spearman');
        Ta = T(ismember(T.array, test), :); y = Ta.(VV{v, 1}); ok = isfinite(y);
        [ra, pa] = corr(Ta.dist(ok), y(ok), 'type', 'Spearman');
        ST.(VV{v, 1}) = [r p sum(s) ra pa sum(ok)];
        fprintf('%-10s vs distance: sites rho %.2f (P %.2g, n %d); arrays rho %.2f (P %.2g, n %d)\n', VV{v, 1}, r, p, sum(s), ra, pa, sum(ok));
    end
    % does response similarity fall off beyond what RF overlap explains?
    s = ts_ & okR & P.rfok & isfinite(respSim);
    [rp, pp] = partialcorr(dS(s), respSim(s), [overlapV4(s), REL(s)], 'type', 'Spearman');
    [ro, po] = corr(overlapV4(s), respSim(s), 'type', 'Spearman');
    fprintf('respSim vs overlapV4: rho %.2f (P %.2g); respSim vs distance | overlap, reliability: rho %.2f (P %.2g), n %d\n', ro, po, rp, pp, sum(s));
    ST.partial = [rp pp sum(s)]; ST.respVsOverlap = [ro po];

    SIM.(M) = struct('T', T, 'ST', ST, 'AM', AM, 'nA', nA, 'arrs', arrs, 'ref', ref, 'dist', dist, 'overlapV4', overlapV4, ...
        'sizeRatio', sizeRatio, 'respSim', respSim, 'respSimAll', respSimAll, 'REL', REL, 'bfit', bfit, 'WIN', WIN);

    %% figure
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 20 14], 'Visible', 'off', ...
        'DefaultAxesFontSize', 7, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'loose', 'Padding', 'compact');
    regc = @(r) COL.(strrep(char(r), '/', '_'));
    % (a) RF map: reference V4 + nearest / farthest test array
    ax = nexttile(tl, 1); hold(ax, 'on'); th = linspace(0, 2 * pi, 60);
    Tt = T(ismember(T.array, test) & T.nRF >= 5, :); [~, o] = sort(Tt.dist); ex = Tt.array(o([1 end]))';
    exc = {COL.IT_V4, COL.IT};
    for i = r0', plot(ax, real(P.c(i)) + P.sz(i) / 2 * cos(th), imag(P.c(i)) + P.sz(i) / 2 * sin(th), 'Color', [COL.V4 0.5], 'LineWidth', 0.5); end
    for e = 1:2
        for i = find(P.arr == ex(e) & P.rfok)'
            plot(ax, real(P.c(i)) + P.sz(i) / 2 * cos(th), imag(P.c(i)) + P.sz(i) / 2 * sin(th), 'Color', [exc{e} 0.45], 'LineWidth', 0.5);
        end
    end
    plot(ax, 0, 0, 'k+', 'MarkerSize', 6);
    lim = 12; set(ax, 'DataAspectRatio', [1 1 1], 'XLim', [-lim lim], 'YLim', [-lim lim], 'Box', 'on');
    title(ax, {sprintf('RFs: V4 A%d (blue)', ref), sprintf('nearest A%d (green), farthest A%d (orange)', ex(1), ex(2))}, 'FontWeight', 'normal', 'FontSize', 6.5);
    xlabel(ax, 'deg'); ylabel(ax, 'deg');
    % (b-d) measures vs distance
    PAN = {'overlapV4', overlapV4, P.rfok, 'RF overlap with best V4 RF (BC)'; ...
           'sizeRatio', sizeRatio, P.rfok, 'log_2 RF size / V4 size at same ecc.'; ...
           'respSim', respSim, okR, 'Response-profile r with V4 (ceiling-corr.)'};
    for v = 1:3
        ax = nexttile(tl, v + 1); hold(ax, 'on');
        rng(v);
        for a = test
            s = P.arr == a & PAN{v, 3} & isfinite(PAN{v, 2});
            if ~any(s), continue; end
            cc = regc(REG{a}); jit = (rand(sum(s), 1) - 0.5) * 0.06 * range(dist(test));
            scatter(ax, dist(a) + jit, PAN{v, 2}(s), 6, cc, 'filled', 'MarkerFaceAlpha', 0.35);
            y = PAN{v, 2}(s); bm = bootstrp(500, @median, y); ci = prctile(bm, [2.5 97.5]);
            errorbar(ax, dist(a), median(y), median(y) - ci(1), ci(2) - median(y), 'k', 'LineWidth', 0.8, 'CapSize', 3);
            plot(ax, dist(a), median(y), 'o', 'MarkerFaceColor', cc, 'MarkerEdgeColor', 'k', 'MarkerSize', 5);
            text(ax, dist(a), ci(2), sprintf('%d', a), 'FontSize', 6, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        end
        % reference array itself: within-V4 value for comparison
        s = P.arr == ref & PAN{v, 3} & isfinite(PAN{v, 2});
        if any(s) && M == 'N', x0 = 0; else, x0 = dist(ref); end
        if any(s), plot(ax, x0, median(PAN{v, 2}(s)), 's', 'MarkerFaceColor', COL.V4, 'MarkerEdgeColor', 'k', 'MarkerSize', 5); end
        if v == 2, yline(ax, 0, ':', 'Color', [0.5 0.5 0.5]); end
        st = ST.(PAN{v, 1});
        title(ax, sprintf('sites rho %.2f (P %.2g); arrays rho %.2f', st(1), st(2), st(4)), 'FontWeight', 'normal', 'FontSize', 6.5);
        ylabel(ax, PAN{v, 4}); xlabel(ax, xlab);
    end
    % (e) array x array response similarity, ordered by distance
    ax = nexttile(tl, 5);
    [~, o] = sort(dist(arrs)); o = o(nA(o) >= 3);
    imagesc(ax, min(AM(o, o), 1), [0 1]); axis(ax, 'square');
    colormap(ax, parula); cb = colorbar(ax); cb.Label.String = 'median ceiling-corr. r';
    set(ax, 'XTick', 1:numel(o), 'YTick', 1:numel(o), 'XTickLabel', string(arrs(o)), 'YTickLabel', string(arrs(o)));
    for x = 1:numel(o), for y = 1:numel(o), if isfinite(AM(o(y), o(x))), text(ax, x, y, sprintf('%.2f', min(AM(o(y), o(x)), 1)), 'FontSize', 5, 'HorizontalAlignment', 'center', 'Color', [1 1 1] * (AM(o(y), o(x)) < 0.6)); end, end, end
    title(ax, {'Array x array response r', sprintf('(ordered by distance; reliability >= %.1f)', REL_MAT)}, 'FontWeight', 'normal', 'FontSize', 6.5);
    % (f) response similarity vs RF overlap
    ax = nexttile(tl, 6); hold(ax, 'on');
    for a = test
        s = P.arr == a & okR & P.rfok & isfinite(respSim);
        scatter(ax, overlapV4(s), respSim(s), 8, regc(REG{a}), 'filled', 'MarkerFaceAlpha', 0.5);
    end
    xlabel(ax, 'RF overlap with best V4 RF (BC)'); ylabel(ax, 'Response-profile r with V4');
    title(ax, {sprintf('rho %.2f', ST.respVsOverlap(1)), sprintf('r vs distance | overlap, reliab.: rho %.2f (P %.2g)', ST.partial(1), ST.partial(2))}, 'FontWeight', 'normal', 'FontSize', 6.5);
    title(tl, sprintf(['Monkey %s: similarity to V4 array %d (green IT/V4, orange IT; blue square = within V4). ' ...
        'Response window %s, reliability \\geq %.1f'], M, ref, WIN, REL_TH), 'FontSize', 7.5);
    exportgraphics(fig, fullfile(FIG, sprintf('it_v4_sim_%s_%s.png', WIN, M)), 'Resolution', 220); close(fig);
end
save(fullfile(FIG, sprintf('it_v4_sim_%s.mat', WIN)), 'SIM', 'REL_TH', 'SETS');

function m = stim_mean(W, ts, sel, nS)
A = sparse(ts(sel), find(sel), 1, nS, numel(ts));
n = full(sum(A, 2)); m = (W * A') ./ max(n', 1); m(:, n == 0) = NaN;
end

function r = rowcorr(A, B)
ok = all(isfinite(A), 1) & all(isfinite(B), 1); A = A(:, ok); B = B(:, ok);
A = A - mean(A, 2); B = B - mean(B, 2);
r = sum(A .* B, 2) ./ sqrt(sum(A .^ 2, 2) .* sum(B .^ 2, 2));
end
