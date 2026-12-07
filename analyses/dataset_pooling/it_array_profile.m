%% it_array_profile.m
% Per-array profile of RF and response properties in V1, V4 and IT, to ask
% whether IT arrays closer to V4 (more posterior) have smaller, less foveal,
% V4-like RFs, and whether an IT RF centre could be inherited from V4.
% Per channel:
%   RF centre and size (deg): THINGS RF mapping, THINGS_RF1s_<M>.mat
%     (44.82 px/deg N, 38.05 px/deg F; F also gives a fit quality, used >= 0.3)
%   visual onset latency (ms): `lats` in the normMUA files of the five group-A
%     shapes sets (median over sets and days)
%   attention: response with the object at the targeted V1 RF attended minus
%     the other attended (group A, all layouts; V1: targeted array only),
%     200-500 ms mean, and per-array latency of the population curve
%     (Paolo's preprocessing + latencyfit_fixed), 95% CI over sites
%   distance to V4: distance (deg) from the RF centre to the nearest V4 RF
%     centre, and the share of the RF disc covered by V4 RF discs
% No physical array map is available, so arrays are ordered by their median
% visual onset latency within each area (a proxy for posterior -> anterior).
% Output: results/dataset_pooling/it_profile/*.png, it_profile.mat
%
% Inputs (workspace, optional): MONKEYS, SNR_TH, NBOOT,
%   F_SPLIT ('code' default | 'table': F IT arrays 9-15, V4 16; outputs *_tsplit*)

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('SNR_TH', 'var'), SNR_TH = 2; end
if ~exist('NBOOT', 'var'), NBOOT = 200; end
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'fig4_9pos_grid'));
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
FIG = fullfile(OUT, 'it_profile'); if ~isfolder(FIG), mkdir(FIG); end
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
RFF = struct('N', [ROOT 'data\data_mat_thick\THINGS_RF1s_N.mat'], 'F', [ROOT 'data\data_mat\THINGS_RF1s_F.mat']);
PPD = struct('N', 44.82, 'F', 38.05);
AREAS = struct('N', {{1:8, 9:12, 13:16}}, 'F', {{1:8, 14:16, 9:13}});
if ~exist('F_SPLIT', 'var'), F_SPLIT = 'code'; end   % 'table': surgery table, F IT arrays 9-15, V4 array 16
STAG = ''; if strcmp(F_SPLIT, 'table'), AREAS.F = {1:8, 16, 9:15}; STAG = '_tsplit'; end
ANAME = {'V1', 'V4', 'IT'}; ACOL = [0.15 0.55 0.30; 0.20 0.45 0.80; 0.85 0.40 0.10];
SETS = {'comp4', 'comp_nat', 'comp_text', 'comp_back100', 'comp_half'};
STEM = struct('N', {{'Shapes_comp4', 'Shapes_comp_nat', 'Shapes_comp_text', 'Shapes_comp_back100', 'Shapes_comp_half'}}, ...
              'F', {{'comp4', 'comp_nat', 'comp_text', 'comp_back100', 'comp_half'}});
[gx, gy] = meshgrid(linspace(-1, 1, 9)); DISC = gx(gx .^ 2 + gy .^ 2 <= 1) + 1i * gy(gx .^ 2 + gy .^ 2 <= 1);
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
PROF = struct();

for M = MONKEYS
    %% channel table
    T = load(RFF.(M));
    ch = (1:1024)'; arr = ceil(ch / 64);
    area = zeros(1024, 1); for a = 1:3, area(ismember(arr, AREAS.(M){a})) = a; end
    c = (double(T.all_centrex(:)) + 1i * double(T.all_centrey(:))) / PPD.(M);
    sz = (double(T.all_szx(:)) + double(T.all_szy(:))) / 2 / PPD.(M);
    q = double(T.all_test_corr(:));
    rfok = isfinite(c) & isfinite(sz) & sz > 0 & (q >= 0.3 | isnan(q));
    % onset latency and SNR from the normMUA files
    LAT = nan(1024, numel(SETS)); SNR = LAT;
    for k = 1:numel(SETS)
        m = matfile([B 'monkey' M filesep 'ObjAtt_' STEM.(M){k} '_normMUA.mat']);
        L = double(m.lats); L(L <= 0) = NaN; LAT(:, k) = median(L, 2, 'omitnan');
        S = double(m.SNR); SNR(:, k) = min(S, [], 2);
    end
    lat = median(LAT, 2, 'omitnan'); snr = median(SNR, 2, 'omitnan');
    good = snr >= SNR_TH;
    % attention (group A, P attended - S attended), per channel trace (all layouts; V1 targeted only)
    TRsum = zeros(1024, 100); TRn = zeros(1024, 1); tbin = [];
    for k = 1:numel(SETS)
        for blk = 1:2
            if blk == 1, f = fullfile(OUT, sprintf('resp_%s_%s.mat', M, SETS{k})); else, f = fullfile(OUT, sprintf('resp_%s_%s_hi.mat', M, SETS{k})); end
            R = load(f, 'stim', 'stimMean', 'tbin', 'chans');
            if ~isfield(R, 'chans'), R.chans = 1:512; end
            tbin = double(R.tbin); st = R.stim;
            key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
            i2 = find(st.fg == 2); i1all = find(st.fg == 1);
            [ff, loc] = ismember(key(i2, :), key(i1all, :), 'rows'); pairs = [i2(ff), i1all(loc(ff))];
            for j = 1:size(pairs, 1)
                rows = 1:numel(R.chans);
                if blk == 1, rows = rows(ceil(R.chans(rows) / 64) == st.arr(pairs(j, 1))); end
                if isempty(rows), continue; end                         % e.g. N array 101 (not V1)
                d = reshape(double(R.stimMean(rows, pairs(j, 1), :) - R.stimMean(rows, pairs(j, 2), :)), numel(rows), []);
                nb = min(size(TRsum, 2), size(d, 2)); TRsum = TRsum(:, 1:nb); d = d(:, 1:nb); tbin = tbin(1:nb);
                TRsum(R.chans(rows), :) = TRsum(R.chans(rows), :) + d; TRn(R.chans(rows)) = TRn(R.chans(rows)) + 1;
            end
        end
    end
    tbin = tbin(1:size(TRsum, 2));
    TR = TRsum ./ max(TRn, 1); TR(TRn == 0, :) = NaN;
    attLate = mean(TR(:, tbin >= 200 & tbin <= 500), 2);
    % distance to V4 RFs
    v4 = find(area == 2 & rfok & good);
    dV4 = nan(1024, 1); covV4 = nan(1024, 1);
    for i = find(rfok)'
        dV4(i) = min(abs(c(i) - c(v4)));
        P = c(i) + sz(i) / 2 * DISC;                                   % RF disc (diameter = size)
        covV4(i) = mean(any(abs(P - c(v4).') <= sz(v4).' / 2, 2));
    end

    %% per-array summary
    arrays = unique(arr(area > 0))';
    A = table();
    for a = arrays
        s = arr == a & good;
        sr = s & rfok;
        if sum(s) < 3, continue; end
        % population attention latency for this array
        sa = find(s & TRn > 0);
        al = NaN; alci = [NaN NaN];
        if numel(sa) >= 3
            al = lat_of(mean(TR(sa, :), 1), tbin);
            bl = nan(NBOOT, 1); rng(a);
            for b = 1:NBOOT, bl(b) = lat_of(mean(TR(sa(randi(numel(sa), numel(sa), 1)), :), 1), tbin); end
            alci = prctile(bl, [2.5 97.5]);
        end
        A = [A; table(a, area(64 * a), sum(s), sum(sr), median(sz(sr)), median(abs(c(sr))), median(real(c(sr))), median(imag(c(sr))), ...
            median(lat(s), 'omitnan'), median(attLate(s), 'omitnan'), al, alci, median(dV4(sr)), median(covV4(sr)), ...
            'VariableNames', {'array', 'area', 'nSite', 'nRF', 'rfSize', 'rfEcc', 'rfX', 'rfY', 'onsetLat', 'attLate', ...
            'attLat', 'attLatCI', 'distV4', 'covV4'})]; %#ok<AGROW>
    end
    fprintf('\nmonkey %s: per array (SNR >= %g; RF size/ecc/distance in deg; latencies in ms)\n', M, SNR_TH);
    disp(A(:, {'array', 'area', 'nSite', 'nRF', 'rfSize', 'rfEcc', 'onsetLat', 'attLate', 'attLat', 'distV4', 'covV4'}));
    % site-level relations within IT
    it = area == 3 & good & rfok & isfinite(lat);
    [r1, p1] = corr(sz(it), lat(it), 'type', 'Spearman', 'rows', 'complete');
    [r2, p2] = corr(sz(it), dV4(it), 'type', 'Spearman', 'rows', 'complete');
    [r3, p3] = corr(sz(it), abs(c(it)), 'type', 'Spearman', 'rows', 'complete');
    fprintf('IT sites (n = %d): RF size vs onset latency rho %.2f (P %.2g); vs distance to V4 rho %.2f (P %.2g); vs eccentricity rho %.2f (P %.2g)\n', ...
        sum(it), r1, p1, r2, p2, r3, p3);
    PROF.(M) = struct('A', A, 'c', c, 'sz', sz, 'lat', lat, 'snr', snr, 'area', area, 'arr', arr, 'rfok', rfok, ...
        'attLate', attLate, 'TR', TR, 'tbin', tbin, 'dV4', dV4, 'covV4', covV4, 'rho', [r1 p1; r2 p2; r3 p3]);

    %% figure 1: RF maps per array (V4 and IT), with all V4 RFs in grey
    hiA = A.array(A.area >= 2)';
    [~, o] = sortrows([A.area(A.area >= 2), A.onsetLat(A.area >= 2)]); hiA = hiA(o);
    nP = numel(hiA); nc = min(4, nP); nr = ceil(nP / nc);
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 4.3 * nc 4.6 * nr], 'Visible', 'off');
    tl = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
    th = linspace(0, 2 * pi, 60);
    lim = 12;
    for a = hiA
        ax = nexttile(tl); hold(ax, 'on');
        for i = v4', plot(ax, real(c(i)) + sz(i) / 2 * cos(th), imag(c(i)) + sz(i) / 2 * sin(th), 'Color', [0.82 0.82 0.82], 'LineWidth', 0.3); end
        s = find(arr == a & good & rfok); ar = A.area(A.array == a);
        for i = s', plot(ax, real(c(i)) + sz(i) / 2 * cos(th), imag(c(i)) + sz(i) / 2 * sin(th), 'Color', [ACOL(ar, :) 0.45], 'LineWidth', 0.6); end
        plot(ax, real(c(s)), imag(c(s)), '.', 'Color', ACOL(ar, :), 'MarkerSize', 6);
        plot(ax, 0, 0, 'k+', 'MarkerSize', 6, 'LineWidth', 1);
        set(ax, 'DataAspectRatio', [1 1 1], 'XLim', [-lim lim], 'YLim', [-lim lim], 'FontSize', 6, 'TickDir', 'out', 'Box', 'on');
        r_ = A(A.array == a, :);
        title(ax, sprintf('%s array %d: size %.1f°, onset %.0f ms', ANAME{ar}, a, r_.rfSize, r_.onsetLat), 'FontWeight', 'normal', 'FontSize', 7);
    end
    title(tl, sprintf('Monkey %s: RFs per V4 and IT array (grey: all V4 RFs; + fixation; degrees)', M), 'FontSize', 8);
    exportgraphics(fig, fullfile(FIG, sprintf('it_rfmaps%s_%s.png', STAG, M)), 'Resolution', 200); close(fig);

    %% figure 2: array profile (ordered by area, then onset latency)
    [~, o] = sortrows([A.area, A.onsetLat]); Ao = A(o, :);
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 18 12], 'Visible', 'off', ...
        'DefaultAxesFontSize', 7, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
    VAR = {'rfSize', 'RF size (deg)'; 'rfEcc', 'RF eccentricity (deg)'; 'onsetLat', 'Visual onset latency (ms)'; ...
           'distV4', 'Distance to nearest V4 RF (deg)'; 'attLate', 'Attention 200-500 ms'; 'attLat', 'Attention latency (ms)'};
    for v = 1:size(VAR, 1)
        ax = subplot(3, 2, v); hold(ax, 'on');
        y = Ao.(VAR{v, 1});
        for i = 1:height(Ao), bar(ax, i, y(i), 0.75, 'FaceColor', ACOL(Ao.area(i), :), 'EdgeColor', 'none'); end
        if strcmp(VAR{v, 1}, 'attLat')
            errorbar(ax, 1:height(Ao), y, y - Ao.attLatCI(:, 1), Ao.attLatCI(:, 2) - y, 'k.', 'CapSize', 2);
        end
        set(ax, 'XTick', 1:height(Ao), 'XTickLabel', arrayfun(@(x) sprintf('%d', x), Ao.array, 'UniformOutput', false), ...
            'XLim', [0.4 height(Ao) + 0.6]);
        ylabel(ax, VAR{v, 2}); if v >= 5, xlabel(ax, 'Array (V1 | V4 | IT, each by onset latency)'); end
    end
    sgtitle(fig, sprintf('Monkey %s: per-array profile (green V1, blue V4, orange IT)', M), 'FontSize', 8);
    exportgraphics(fig, fullfile(FIG, sprintf('it_profile%s_%s.png', STAG, M)), 'Resolution', 220); close(fig);

    %% figure 3: IT sites, RF size against onset latency / distance to V4 / eccentricity
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 18 5.6], 'Visible', 'off', ...
        'DefaultAxesFontSize', 7, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
    X = {lat, 'Visual onset latency (ms)'; dV4, 'Distance to nearest V4 RF (deg)'; abs(c), 'RF eccentricity (deg)'};
    itA = unique(arr(it))'; cmA = lines(numel(itA));
    for p = 1:3
        ax = subplot(1, 3, p); hold(ax, 'on');
        for k = 1:numel(itA)
            s = it & arr == itA(k);
            scatter(ax, X{p, 1}(s), sz(s), 12, cmA(k, :), 'filled', 'MarkerFaceAlpha', 0.7, 'DisplayName', sprintf('array %d', itA(k)));
        end
        xlabel(ax, X{p, 2}); if p == 1, ylabel(ax, 'IT RF size (deg)'); legend(ax, 'Location', 'best', 'Box', 'off', 'FontSize', 6); end
        title(ax, sprintf('rho %.2f (P %.2g)', PROF.(M).rho(p, 1), PROF.(M).rho(p, 2)), 'FontWeight', 'normal');
    end
    sgtitle(fig, sprintf('Monkey %s: IT sites (Spearman over sites)', M), 'FontSize', 8);
    exportgraphics(fig, fullfile(FIG, sprintf('it_sites%s_%s.png', STAG, M)), 'Resolution', 220); close(fig);
end
save(fullfile(FIG, ['it_profile' STAG '.mat']), 'PROF', 'SNR_TH');

function lat = lat_of(tr, tbin)
t1 = ceil(tbin(1)):floor(tbin(end));
y = interp1(tbin, tr, t1, 'linear', 'extrap'); y = movmean(y, 40); y = y - mean(y(t1 < 0));
yp = [y, repmat(max(y(t1 > 400)), 1, 200)]; tp = (t1(1):t1(end) + 200) / 1000;
try, l = latencyfit_fixed(yp, tp); lat = l * 1000; catch, lat = NaN; end
end
