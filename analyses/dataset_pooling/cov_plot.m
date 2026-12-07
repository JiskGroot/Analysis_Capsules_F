%% cov_plot.m
% Coverage maps from the cov_build.m caches. Every V1 site's RF centre on every
% kept trial is placed in the template frame of the crocodile and of the
% monkey, and counted separately for trials on which that object was the
% attended one (on top) or the distractor.
%
% Outputs (OUT_DIR):
%   cov_maps_<M>.png      rows = datasets + pooled groups, columns = croc att / croc dist / monkey att / monkey dist
%   cov_summary_<M>.png   coverage of object area per dataset and pooled, pairwise overlap
%   cov_summary.mat       numbers behind the summary (both monkeys)
%
% Inputs (workspace, optional): MONKEYS, OUT_DIR, SNR_MIN (sites with SNR below are
%   dropped; NaN SNR kept), BIN (template units), MIN_COUNT (site-trials for a bin to count as covered)

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling'; end
if ~exist('SNR_MIN', 'var'), SNR_MIN = 2; end
if ~exist('BIN', 'var'), BIN = 10; end
if ~exist('MIN_COUNT', 'var'), MIN_COUNT = 20; end

GROUPS = struct('name', {'A', 'B'}, ...
    'sets', {{'comp4', 'comp_nat', 'comp_text', 'comp_back100', 'comp_half'}, ...
             {'nat_9pos4', 'nat_grid4', 'back_grid4', 'back_grid_half_NEW1'}});
LABEL = containers.Map( ...
    {'comp4','comp_nat','comp_text','comp_back100','comp_half','nat_9pos4','nat_grid4','back_grid4','back_grid_half_NEW1'}, ...
    {'comp4 (silhouette)','comp\_nat (grey)','comp\_text','comp\_back100 (scene)','comp\_half intact','nat\_9pos4','nat\_grid4 (GC grid)','back\_grid4 (GC grid, city)','grid\_half intact (screen grid)'});
PANEL = {'crocodile attended', 'crocodile distractor', 'monkey attended', 'monkey distractor'};
if ~exist('FRAME', 'var'), FRAME = 'true'; end
% True RF frame from rf_frame_check.m (onset response vs object coverage):
% screen = k * (x_file + i * sy * y_file). N 2022 map: k 0.75 (comp_nat);
% N 2024 map: k 0.85, F map: k 0.85 with y flipped (both nat_9pos4); scaled by
% px/deg for comp_half 2023 (28.93 / 25.86) and the 2025 grid (25.62 / 22.85).
TRUEK.N = containers.Map({'comp4','comp_nat','comp_text','comp_back100','comp_half','nat_9pos4','nat_grid4','back_grid4','back_grid_half_NEW1'}, ...
    {0.75, 0.75, 0.75, 0.75, 0.75 * 28.93 / 25.86, 0.85, 0.85, 0.85, 0.85 * 25.62 / 22.85});
TRUEK.F = containers.Map({'comp4','comp_nat','comp_text','comp_back100','comp_half','nat_9pos4','back_grid4','back_grid_half_NEW1'}, ...
    {0.85, 0.85, 0.85, 0.85, 0.85, 0.85, 0.85, 0.85 * 25.62 / 22.85});
TRUESY = struct('N', 1, 'F', -1);
SUM = struct();

for M = MONKEYS
    allSets = [GROUPS.sets];
    have = cellfun(@(s) isfile(fullfile(OUT_DIR, sprintf('cov_%s_%s.mat', M, s))), allSets);
    sets = allSets(have);
    % template frames: extent = outline bounding box + 50% margin
    O = load(fullfile(OUT_DIR, sprintf('cov_%s_%s.mat', M, sets{1})), 'info');
    TPL = O.info.TPL;
    for c = 1:2
        w = TPL(c).w;
        x0 = min(real(w)); x1 = max(real(w)); y0 = min(imag(w)); y1 = max(imag(w));
        mx = 0.5 * (x1 - x0); my = 0.5 * (y1 - y0);
        E(c).xe = (x0 - mx):BIN:(x1 + mx); E(c).ye = (y0 - my):BIN:(y1 + my); %#ok<SAGROW>
        [XC, YC] = meshgrid(E(c).xe(1:end - 1) + BIN / 2, E(c).ye(1:end - 1) + BIN / 2);
        E(c).inside = inpolygon(XC, YC, real(w), imag(w));
    end

    nS = numel(sets);
    H = cell(nS, 4); stats = table();
    for k = 1:nS
        Ld = load(fullfile(OUT_DIR, sprintf('cov_%s_%s.mat', M, sets{k})));
        T = Ld.T; site = Ld.site;
        info = Ld.info;
        kT = TRUEK.(M)(sets{k}); sy = TRUESY.(M);
        if strcmp(FRAME, 'ydown'), sy = 1; end           % true scale, y as stored (shows the flip alone)
        if any(strcmp(FRAME, {'true', 'ydown'}))         % RF-file coords -> true screen position
            raw = site.c / info.k;
            site.c = kT * (real(raw) + 1i * sy * imag(raw));
            site.r = kT * site.r / info.k;
        end
        % where the design put the targeted RF vs where that array's RF really is
        okA = ~isnan(info.designedRF) & ~isnan(info.fileMedian);
        trueA = kT * (real(info.fileMedian) + 1i * sy * imag(info.fileMedian));
        offPx = median(abs(info.designedRF(okA) - trueA(okA)));
        offRF = offPx / median(site.r);
        site = site(isnan(site.snr) | site.snr >= SNR_MIN, :);
        c = site.c.';                                    % 1 x nSite
        nT = height(T);
        % template coordinates of every RF centre (nT x nSite), in P's and S's frame
        wP = (c - T.bP) ./ T.aP;
        wS = (c - T.bS) ./ T.aS;
        wS(T.refl, :) = conj(wS(T.refl, :));
        clsP = T.cls; clsS = 3 - T.cls;
        attP = T.fg == 2;                                % P on top and attended
        cnt = zeros(1, 4); onAtt = 0; onDis = 0; nAll = 0;
        for p = 1:4
            cl = 1 + (p > 2); att = mod(p, 2) == 1;
            % trials where class cl plays the requested role, and whether that is P or S
            selP = clsP == cl & attP == att;
            selS = clsS == cl & (~attP) == att;
            W = [reshape(wP(selP, :), [], 1); reshape(wS(selS, :), [], 1)];
            h = histcounts2(imag(W), real(W), E(cl).ye, E(cl).xe);
            H{k, p} = h;
            cnt(p) = numel(W);
        end
        % where do RF centres land (attended object on top)
        inP = false(nT, numel(c)); inS = inP;
        for cl = 1:2
            w = TPL(cl).w;
            r = clsP == cl; inP(r, :) = reshape(inpolygon(real(wP(r, :)), imag(wP(r, :)), real(w), imag(w)), sum(r), []);
            r = clsS == cl; inS(r, :) = reshape(inpolygon(real(wS(r, :)), imag(wS(r, :)), real(w), imag(w)), sum(r), []);
        end
        inAtt = inP; inAtt(~attP, :) = inS(~attP, :);
        inDis = inS; inDis(~attP, :) = inP(~attP, :);
        onAtt = mean(inAtt(:)); onDis = mean(inDis(:) & ~inAtt(:));
        rT = site.r.' ./ abs(T.aP);                      % RF radius in template units
        stats = [stats; table(string(sets{k}), nT, numel(c), nT * numel(c), onAtt, onDis, 1 - onAtt - onDis, ...
            median(rT(:), 'omitnan'), info.k, kT, offPx, offRF, ...
            'VariableNames', {'set', 'trials', 'sites', 'siteTrials', 'fracAtt', 'fracDis', 'fracBack', 'rfRadiusTpl', 'kDesign', 'kTrue', 'targetOffPx', 'targetOffRF'})]; %#ok<AGROW>
        fprintf('%s %-20s trials %5d sites %3d | on attended %.2f distractor %.2f background %.2f | RF radius %.0f tpl | k design %.3f true %.3f | targeted RF off by %.0f px (%.1f RF radii)\n', ...
            M, sets{k}, nT, numel(c), onAtt, onDis, 1 - onAtt - onDis, median(rT(:), 'omitnan'), info.k, kT, offPx, offRF);
    end

    % pooled groups
    rows = sets; Hall = H;
    for g = 1:numel(GROUPS) + 1
        if g <= numel(GROUPS), mem = ismember(sets, GROUPS(g).sets); nm = sprintf('pooled %s', GROUPS(g).name);
        else, mem = true(1, nS); nm = 'pooled A + B'; end
        for p = 1:4
            Hp{p} = sum(cat(3, H{mem, p}), 3); %#ok<SAGROW>
        end
        Hall(end + 1, :) = Hp; rows{end + 1} = nm; %#ok<SAGROW>
    end

    % coverage fraction of object area (bins inside the outline with >= MIN_COUNT)
    nR = numel(rows);
    covf = zeros(nR, 4);
    for r = 1:nR
        for p = 1:4
            cl = 1 + (p > 2);
            covf(r, p) = mean(Hall{r, p}(E(cl).inside) >= MIN_COUNT);
        end
    end
    % pairwise overlap (Jaccard of covered object bins, mean over the 4 panels)
    J = nan(nS);
    for a = 1:nS
        for b = 1:nS
            v = zeros(1, 4);
            for p = 1:4
                cl = 1 + (p > 2);
                A_ = Hall{a, p}(E(cl).inside) >= MIN_COUNT; B_ = Hall{b, p}(E(cl).inside) >= MIN_COUNT;
                v(p) = sum(A_ & B_) / max(1, sum(A_ | B_));
            end
            J(a, b) = mean(v);
        end
    end
    SUM.(M) = struct('sets', {sets}, 'rows', {rows}, 'covf', covf, 'J', J, 'stats', stats, 'MIN_COUNT', MIN_COUNT, 'BIN', BIN, 'SNR_MIN', SNR_MIN);

    %% figure 1: maps
    cmax = 0;
    for r = 1:nR, for p = 1:4, cmax = max(cmax, max(Hall{r, p}(:))); end, end
    clim_ = [0 log10(cmax + 1)];
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 26 3.3 * nR + 2], 'Visible', 'off');
    tl = tiledlayout(nR, 4, 'TileSpacing', 'tight', 'Padding', 'compact');
    cm = flipud(gray(256)); cm = cm(20:end, :);
    for r = 1:nR
        for p = 1:4
            cl = 1 + (p > 2);
            ax = nexttile(tl);
            imagesc(ax, E(cl).xe([1 end]) + [BIN -BIN] / 2, E(cl).ye([1 end]) + [BIN -BIN] / 2, log10(Hall{r, p} + 1));
            set(ax, 'YDir', 'normal', 'CLim', clim_); colormap(ax, cm); axis(ax, 'image', 'off'); hold(ax, 'on');
            w = TPL(cl).w;
            if mod(p, 2) == 1, col = [0.42 0.46 0.20]; else, col = [0.40 0.40 0.60]; end
            plot(ax, real([w; w(1)]), imag([w; w(1)]), 'Color', col, 'LineWidth', 1.2);
            cue = TPL(cl).cue; plot(ax, real(cue), imag(cue), '.', 'Color', [0.85 0.65 0], 'MarkerSize', 10);
            text(ax, E(cl).xe(1), E(cl).ye(end), sprintf(' %.0f%%', 100 * covf(r, p)), 'VerticalAlignment', 'top', 'FontSize', 7, 'Color', [0.2 0.2 0.2]);
            if r == 1, title(ax, PANEL{p}, 'FontSize', 8, 'FontWeight', 'normal'); end
            if p == 1
                lab = strrep(regexprep(rows{r}, '^back_grid_half_NEW1$', 'grid_half'), '_', '\_');
                text(ax, E(cl).xe(1) - 0.04 * range(E(cl).xe), mean(E(cl).ye), lab, 'Rotation', 90, ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 7.5);
            end
        end
    end
    cb = colorbar(nexttile(tl, 4)); cb.Layout.Tile = 'east';
    cb.Label.String = 'log_{10}(site \times trials + 1)'; cb.FontSize = 7;
    title(tl, sprintf('Monkey %s: V1 RF centres in the object frame (SNR \\geq %g; bin %d; %% = object area with \\geq %d site-trials)', ...
        M, SNR_MIN, BIN, MIN_COUNT), 'FontSize', 9);
    exportgraphics(fig, fullfile(OUT_DIR, sprintf('cov_maps_%s_%s.png', M, FRAME)), 'Resolution', 170);
    close(fig);

    %% figure 2: summary
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 24 9], 'Visible', 'off');
    tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    ax = nexttile(tl);
    b = barh(ax, flipud(covf * 100), 'grouped');
    cols = [0.42 0.46 0.20; 0.70 0.73 0.55; 0.40 0.40 0.60; 0.68 0.68 0.82];
    for i = 1:4, b(i).FaceColor = cols(i, :); b(i).EdgeColor = 'none'; end
    lab = rows; for i = 1:numel(lab), if isKey(LABEL, lab{i}), lab{i} = LABEL(lab{i}); end, end
    set(ax, 'YTick', 1:nR, 'YTickLabel', flip(lab), 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
    xlabel(ax, sprintf('object area covered (%%, \\geq %d site-trials per bin)', MIN_COUNT));
    legend(ax, PANEL, 'Location', 'southoutside', 'NumColumns', 2, 'Box', 'off', 'FontSize', 7);
    ax = nexttile(tl);
    imagesc(ax, J, [0 1]); axis(ax, 'image'); colormap(ax, flipud(gray));
    labs = sets; for i = 1:numel(labs), if isKey(LABEL, labs{i}), labs{i} = LABEL(labs{i}); end, end
    set(ax, 'XTick', 1:nS, 'XTickLabel', labs, 'YTick', 1:nS, 'YTickLabel', labs, 'FontSize', 7, 'XTickLabelRotation', 40, 'TickDir', 'out');
    for a = 1:nS, for b2 = 1:nS
        text(ax, b2, a, sprintf('%.2f', J(a, b2)), 'HorizontalAlignment', 'center', 'FontSize', 6.5, 'Color', [1 1 1] * (J(a, b2) > 0.5));
    end, end
    title(ax, 'overlap of covered object area (Jaccard)', 'FontSize', 8, 'FontWeight', 'normal');
    title(tl, sprintf('Monkey %s', M), 'FontSize', 9);
    exportgraphics(fig, fullfile(OUT_DIR, sprintf('cov_summary_%s_%s.png', M, FRAME)), 'Resolution', 170);
    close(fig);
end
save(fullfile(OUT_DIR, sprintf('cov_summary_%s.mat', FRAME)), 'SUM');
