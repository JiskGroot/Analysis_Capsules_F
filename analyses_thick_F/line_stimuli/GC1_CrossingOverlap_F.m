% GC1_CrossingOverlap_N.m
% Nilsson: identifies which G1 recording sites have their RF overlapping
% the GC crossing zone ('between the legs'), per stimulus configuration.
%
% Outputs (per area):
%   CrossOverlap(s)       — one entry per stimulus (sorted by stimNum):
%     .stimNum              original stimulus number
%     .G1siteIdxLocal       G1 site indices in local coords (1:nSitesArea)
%     .G1siteIdxOrig        G1 site indices in original full-array coords
%     .onCrossing           logical [nG1 x 1] — RF on crossing for this stim
%     .onCrossingIdxLocal   subset of G1siteIdxLocal where onCrossing==true
%     .onCrossingIdxOrig    subset of G1siteIdxOrig where onCrossing==true
%     .nG1Sites             total number of G1 sites
%     .nOnCrossing          count of G1 sites on crossing for this stim
%     .fracOnCrossing       nOnCrossing / nG1Sites
%
%   CrossOverlapSummary   — aggregate statistics and site list
%
% Saved to: results/GC1_CrossingOverlap_{V1,V4,IT}_N.mat
% Figures:  results/fig_nilsson/GC1_CrossingOverlap/

repoRoot = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
addpath(repoRoot);
addpath(genpath(fullfile(repoRoot, 'analyses_figaro')));
addpath(genpath(fullfile(repoRoot, 'core')));
addpath(genpath(fullfile(repoRoot, 'utils')));

cfg          = config();
monkeySuffix = "F";

areaLabels  = {'V1', 'V4', 'IT'};
ggroupFiles = { ...
    fullfile(cfg.resultsDir, 'grouped_alonggc_polygons_stim38_N8_d20_allvis_snr0p70_wdprime.mat'), ...
    fullfile(cfg.resultsDir, 'grouped_alonggc_polygons_V4_N_stim038_N8_d12_allvis_snr0p70_wdprime.mat'), ...
    fullfile(cfg.resultsDir, 'grouped_alonggc_polygons_IT_N_stim038_N8_d12_allvis_snr0p70_wdprime.mat')};
tallFiles   = { ...
    fullfile(cfg.matDir, 'Tall_V1_lines_N.mat'), ...
    fullfile(cfg.matDir, 'Tall_V4_lines_N.mat'), ...
    fullfile(cfg.matDir, 'Tall_IT_lines_N.mat')};
tallVarNames = {'Tall_V1', 'Tall_V4', 'Tall_IT'};

figDir = fullfile(cfg.resultsDir, 'fig_nilsson', 'GC1_CrossingOverlap');
if ~exist(figDir, 'dir'), mkdir(figDir); end

% =========================================================================
for aIdx = 1:numel(areaLabels)
    area = areaLabels{aIdx};
    fprintf('\n===== %s Nilsson: G1 crossing overlap =====\n', area);

    Sg = load(ggroupFiles{aIdx});  GGROUP = Sg.G;  CT = GGROUP.comboTable;
    St = load(tallFiles{aIdx});    Tall   = St.(tallVarNames{aIdx});
    nStim = numel(Tall);

    if strcmp(area, 'V1')
        nSitesArea = 512;  siteRows = (1:512).';  RFrange = [];
    else
        RFrange    = St.RFrange(:);
        nSitesArea = numel(RFrange);
        siteRows   = (1:nSitesArea).';
    end

    % Sort stimuli by stimNum
    stimNums          = arrayfun(@(x) x.stimNum, Tall(:));
    [sortedNums, ordS] = sort(stimNums(:));
    TallSorted        = Tall(ordS);

    % G1 site indices in local coords (1:nSitesArea)
    CT_g1          = CT(double(CT.groupIdx) == 1, :);
    g1SiteIdxLocal = sort(unique(double(CT_g1.siteIdx)));
    nG1            = numel(g1SiteIdxLocal);

    % Map to original (full-array) indices
    if isempty(RFrange)
        g1SiteIdxOrig = g1SiteIdxLocal;
    else
        g1SiteIdxOrig = RFrange(g1SiteIdxLocal);
    end

    % RF pixel positions (from first stimulus, visual-field centred)
    T0   = TallSorted(1).T;
    Xpx  = double(T0.x_px(siteRows));
    Ypx  = double(T0.y_px(siteRows));
    ctrX = median(Xpx(isfinite(Xpx)));
    ctrY = median(Ypx(isfinite(Ypx)));
    allXvis = Xpx - ctrX;          % rightward positive
    allYvis = ctrY - Ypx;          % upward positive
    g1Xvis  = allXvis(g1SiteIdxLocal);
    g1Yvis  = allYvis(g1SiteIdxLocal);

    % ---------------------------------------------------------------
    % Build overlap matrix  [nG1 x nStim]
    % ---------------------------------------------------------------
    ovMat = false(nG1, nStim);
    for st = 1:nStim
        ov = logical(TallSorted(st).T.overlap(siteRows));
        ovMat(:, st) = ov(g1SiteIdxLocal);
    end

    % Per-stimulus statistics
    perStimN    = sum(ovMat, 1);       % # G1 sites on crossing per stim
    perStimFrac = perStimN / nG1;      % fraction

    % Per-site statistics
    perSiteFrac      = sum(ovMat, 2) / nStim;   % fraction of stims on crossing
    isEverOnCrossing = any(ovMat, 2);            % ever on crossing

    % Overall percentage  (unit x stim pairs)
    pctUnitsXStims = 100 * sum(ovMat(:)) / numel(ovMat);
    nEver          = sum(isEverOnCrossing);

    fprintf('  G1 sites : %d total | %d ever on crossing (%.1f%%)\n', nG1, nEver, 100*nEver/nG1);
    fprintf('  Stimuli  : %d/%d have any overlap | mean %.2f%%  max %.2f%%\n', ...
        sum(perStimN>0), nStim, 100*mean(perStimFrac), 100*max(perStimFrac));
    fprintf('  Overall unit x stim : %.2f%%\n', pctUnitsXStims);

    % ---------------------------------------------------------------
    % Build CrossOverlap struct  (one entry per stim, sorted by stimNum)
    % ---------------------------------------------------------------
    CrossOverlap = struct( ...
        'stimNum',0,'G1siteIdxLocal',[],'G1siteIdxOrig',[], ...
        'onCrossing',[],'onCrossingIdxLocal',[],'onCrossingIdxOrig',[], ...
        'nG1Sites',0,'nOnCrossing',0,'fracOnCrossing',0);
    CrossOverlap = repmat(CrossOverlap, nStim, 1);

    for st = 1:nStim
        CrossOverlap(st).stimNum            = sortedNums(st);
        CrossOverlap(st).G1siteIdxLocal     = g1SiteIdxLocal;
        CrossOverlap(st).G1siteIdxOrig      = g1SiteIdxOrig;
        CrossOverlap(st).onCrossing         = ovMat(:, st);
        CrossOverlap(st).onCrossingIdxLocal = g1SiteIdxLocal(ovMat(:, st));
        CrossOverlap(st).onCrossingIdxOrig  = g1SiteIdxOrig(ovMat(:, st));
        CrossOverlap(st).nG1Sites           = nG1;
        CrossOverlap(st).nOnCrossing        = perStimN(st);
        CrossOverlap(st).fracOnCrossing     = perStimFrac(st);
    end

    CrossOverlapSummary.area             = area;
    CrossOverlapSummary.monkey           = 'N';
    CrossOverlapSummary.nG1Sites         = nG1;
    CrossOverlapSummary.nStim            = nStim;
    CrossOverlapSummary.G1siteIdxLocal   = g1SiteIdxLocal;
    CrossOverlapSummary.G1siteIdxOrig    = g1SiteIdxOrig;
    CrossOverlapSummary.G1Xvis           = g1Xvis;
    CrossOverlapSummary.G1Yvis           = g1Yvis;
    CrossOverlapSummary.perSiteFrac      = perSiteFrac;
    CrossOverlapSummary.isEverOnCrossing = isEverOnCrossing;
    CrossOverlapSummary.nSitesEver       = nEver;
    CrossOverlapSummary.pctSitesEver     = 100 * nEver / nG1;
    CrossOverlapSummary.pctUnitsXStims   = pctUnitsXStims;
    CrossOverlapSummary.perStimFrac      = perStimFrac(:)';
    CrossOverlapSummary.stimNums         = sortedNums(:)';

    % Save
    saveFile = fullfile(cfg.resultsDir, sprintf('GC1_CrossingOverlap_%s_N.mat', area));
    save(saveFile, 'CrossOverlap', 'CrossOverlapSummary');
    fprintf('  Saved: %s\n', saveFile);

    % ---------------------------------------------------------------
    % Figure 1: Heatmap + per-site + per-stim distributions
    % ---------------------------------------------------------------
    [~, siteSortOrd] = sort(perSiteFrac, 'descend');

    fig1 = figure('Color','w','Position',[30 30 1380 680], ...
        'Name', sprintf('%s-N: G1 Crossing Overlap — Overview', area));

    % Heatmap  [nG1 x nStim], sites sorted by crossing frequency
    ax1 = subplot('Position', [0.06 0.20 0.56 0.68]);
    imagesc(ax1, ovMat(siteSortOrd, :));
    colormap(ax1, [0.94 0.94 0.94; 0.15 0.38 0.78]);   % light-gray=off, blue=on
    xlabel(ax1, 'Stimulus index', 'FontSize', 9);
    ylabel(ax1, sprintf('G1 sites (n=%d, sorted by crossing frequency)', nG1), 'FontSize', 9);
    title(ax1, sprintf('%s-N  G1: RF on crossing zone — site × stimulus matrix', area), ...
        'FontSize', 10, 'FontWeight', 'bold');
    % Divider line between sites that ever vs never overlap
    firstZeroRow = find(perSiteFrac(siteSortOrd) == 0, 1, 'first');
    if ~isempty(firstZeroRow) && firstZeroRow > 1
        yline(ax1, firstZeroRow - 0.5, 'r--', 'LineWidth', 1.8);
        text(ax1, nStim * 0.02, firstZeroRow - 1.2, ...
            sprintf('%d candidate sites', firstZeroRow - 1), ...
            'Color', 'r', 'FontSize', 8, 'FontWeight', 'bold');
    elseif isempty(firstZeroRow)
        text(ax1, nStim * 0.02, 1.5, sprintf('All %d sites on crossing (some stims)', nG1), ...
            'Color', 'r', 'FontSize', 8, 'FontWeight', 'bold');
    end
    box(ax1, 'on');

    % Per-site crossing fraction (sorted horizontal bar, aligned to heatmap y-axis)
    ax2 = subplot('Position', [0.64 0.20 0.14 0.68]);
    barh(ax2, 1:nG1, perSiteFrac(siteSortOrd)*100, 1, ...
        'FaceColor', [0.15 0.38 0.78], 'EdgeColor', 'none');
    if ~isempty(firstZeroRow) && firstZeroRow > 1
        yline(ax2, firstZeroRow - 0.5, 'r--', 'LineWidth', 1.8);
    end
    xlabel(ax2, '% stims on crossing', 'FontSize', 8);
    xlim(ax2, [0, max(perSiteFrac)*100 * 1.15 + 0.5]);
    set(ax2, 'YDir', 'reverse', 'YLim', [0.5 nG1+0.5], 'YTick', [], 'FontSize', 8);
    title(ax2, 'Per-site', 'FontSize', 9);
    grid(ax2, 'on');  box(ax2, 'off');

    % Per-stimulus crossing fraction (bottom strip)
    ax3 = subplot('Position', [0.06 0.06 0.72 0.10]);
    bar(ax3, 1:nStim, perStimFrac*100, 1, ...
        'FaceColor', [0.15 0.38 0.78], 'EdgeColor', 'none');
    if max(perStimFrac) > 0
        yline(ax3, mean(perStimFrac)*100, 'r-', 'LineWidth', 1.5);
    end
    xlim(ax3, [0.5 nStim+0.5]);
    xlabel(ax3, 'Stimulus index', 'FontSize', 8);
    ylabel(ax3, '% G1', 'FontSize', 7);
    title(ax3, sprintf('Per-stimulus: %% of G1 sites on crossing  (mean = %.2f%%)', ...
        100*mean(perStimFrac)), 'FontSize', 9);
    grid(ax3, 'on');  box(ax3, 'off');

    sgtitle(fig1, sprintf(['%s Nilsson — G1:  %.2f%% of unit x stim pairs overlap crossing  |  ' ...
        '%d/%d sites ever on crossing (%.0f%%)  |  %d/%d stims have any overlap'], ...
        area, pctUnitsXStims, nEver, nG1, 100*nEver/nG1, sum(perStimN>0), nStim), ...
        'FontSize', 10, 'FontWeight', 'bold');

    % ---------------------------------------------------------------
    % Figure 2: Spatial RF map
    % ---------------------------------------------------------------
    fig2 = figure('Color','w','Position',[80 80 1000 480], ...
        'Name', sprintf('%s-N: G1 Crossing — RF Map', area));

    nonG1Mask = true(nSitesArea, 1);
    nonG1Mask(g1SiteIdxLocal) = false;
    noOvG1 = ~isEverOnCrossing;
    ovG1   =  isEverOnCrossing;

    % Left: color G1 sites by crossing frequency
    ax21 = subplot(1,2,1);
    hold(ax21,'on');
    scatter(ax21, allXvis(nonG1Mask), allYvis(nonG1Mask), 4, [0.85 0.85 0.85], ...
        'filled', 'MarkerEdgeColor','none');
    if any(noOvG1)
        scatter(ax21, g1Xvis(noOvG1), g1Yvis(noOvG1), 18, [0.65 0.65 0.65], ...
            'filled', 'MarkerEdgeColor','none');
    end
    if any(ovG1)
        dotSz = 20 + 90 * perSiteFrac(ovG1);
        scatter(ax21, g1Xvis(ovG1), g1Yvis(ovG1), dotSz, perSiteFrac(ovG1)*100, ...
            'filled', 'MarkerEdgeColor',[0.20 0.20 0.20], 'LineWidth', 0.5);
        colormap(ax21, flipud(hot(256)));
        clim(ax21, [0 max(perSiteFrac(ovG1))*100]);
        cb = colorbar(ax21);
        ylabel(cb, '% stims on crossing', 'FontSize', 8);
    end
    plot(ax21, 0, 0, 'k+', 'MarkerSize', 18, 'LineWidth', 2.5);
    axis(ax21, 'equal');  grid(ax21, 'on');  box(ax21, 'off');
    xlabel(ax21, 'RF x (px from center)', 'FontSize', 8);
    ylabel(ax21, 'RF y (px from center)', 'FontSize', 8);
    title(ax21, sprintf('%s-N G1 sites\ncolor + size = %% stims on GC crossing\n(+ = GC crossing zone)', area), ...
        'FontSize', 9);

    % Right: candidate vs non-candidate
    ax22 = subplot(1,2,2);
    hold(ax22,'on');
    scatter(ax22, allXvis(nonG1Mask), allYvis(nonG1Mask), 4, [0.85 0.85 0.85], ...
        'filled', 'MarkerEdgeColor','none');
    h1 = scatter(ax22, g1Xvis(noOvG1), g1Yvis(noOvG1), 22, [0.62 0.62 0.62], ...
        'filled', 'MarkerEdgeColor','none');
    h2 = scatter(ax22, g1Xvis(ovG1), g1Yvis(ovG1), 42, [0.85 0.15 0.10], ...
        'filled', 'MarkerEdgeColor',[0.50 0.05 0.05], 'LineWidth', 0.8);
    plot(ax22, 0, 0, 'k+', 'MarkerSize', 18, 'LineWidth', 2.5);
    legend(ax22, [h1 h2], ...
        {sprintf('Never on crossing  (n=%d)', sum(noOvG1)), ...
         sprintf('Crossing candidate  (n=%d)', sum(ovG1))}, ...
        'Location','best', 'FontSize', 8, 'Box', 'off');
    axis(ax22, 'equal');  grid(ax22, 'on');  box(ax22, 'off');
    xlabel(ax22, 'RF x (px from center)', 'FontSize', 8);
    ylabel(ax22, 'RF y (px from center)', 'FontSize', 8);
    title(ax22, sprintf('%s-N G1: crossing candidates\n(red = RF overlaps crossing in \x22651 stim)', area), ...
        'FontSize', 9);

    sgtitle(fig2, sprintf('%s Nilsson — G1 RF map: %d/%d sites are crossing candidates', ...
        area, nEver, nG1), 'FontSize', 11, 'FontWeight', 'bold');

    save_open_figs(figDir);
    close all;
    clear CrossOverlap CrossOverlapSummary ovMat GGROUP Tall CT CT_g1
end

fprintf('\n=== All done. Files saved to %s  /  %s ===\n', cfg.resultsDir, figDir);
