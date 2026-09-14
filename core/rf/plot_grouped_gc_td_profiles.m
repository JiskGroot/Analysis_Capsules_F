function F = plot_grouped_gc_td_profiles(GGROUP, R_resp, Tall, SNRnorm, varargin)
% PLOT_GROUPED_GC_TD_PROFILES
% Plot mean target (blue) and distractor (red) response profiles over time,
% one subplot per growth-cone group, in a single 2-row x 4-col figure.
%
% Required inputs:
%   GGROUP   : output of build_grouped_alonggc_polygons_allbins
%   R_resp   : response struct with R_resp.meanAct [nSites x nStim x nBins]
%              and R_resp.nTrials. For V4/IT, decimate to area channels first.
%   Tall     : stimulus RF table struct array (Tall_V1, Tall_V4, or Tall_IT)
%   SNRnorm  : normalization struct from compute_snr_per_color_sites
%              (fields: muSpont, muYellowEarly, muYellowLate, muPurpleEarly, muPurpleLate)
%
% Name/value options:
%   'smoothW'        moving-average bins (default 3)
%   'stimOnsetMs'    vertical onset marker in ms (default 0)
%   'colorT'         target line color [R G B] (default blue [0.18 0.45 0.69])
%   'colorD'         distractor line color [R G B] (default red [0.80 0.23 0.20])
%   'lineWidth'      line width (default 1.8)
%   'fillAlpha'      SEM shading transparency 0..1 (default 0.20)
%   'timeRef'        'center'|'start'|'end' for time axis (default 'center')
%   'excludeOverlap' exclude overlap-flagged site/stimulus combos (default true)
%   'useSiteWeights' use GGROUP.comboTable.siteWeight for group means (default true)
%   'areaLabel'      string prepended to figure/subplot titles (default '')
%   'verbose'        print progress (default true)
%
% Output F:
%   F.groupMeanT  [nGroups x nBins] group-mean normalized target response
%   F.groupMeanD  [nGroups x nBins] group-mean normalized distractor response
%   F.groupSEMT   [nGroups x nBins] unweighted SEM of target response
%   F.groupSEMD   [nGroups x nBins] unweighted SEM of distractor response
%   F.groupNT     [nGroups x nBins] number of finite combos per bin (T)
%   F.groupND     [nGroups x nBins] number of finite combos per bin (D)
%   F.t           [nBins x 1] time axis in ms
%   F.fig         figure handle
%   F.axes        [1 x nGroups] subplot axes handles
%   F.options     options struct

p = inputParser;
p.addParameter('smoothW',        3,                 @(x) isnumeric(x) && isscalar(x) && x >= 1);
p.addParameter('stimOnsetMs',    0,                 @(x) isnumeric(x) && isscalar(x));
p.addParameter('colorT',         [0.18 0.45 0.69],  @(x) isnumeric(x) && numel(x) == 3);
p.addParameter('colorD',         [0.80 0.23 0.20],  @(x) isnumeric(x) && numel(x) == 3);
p.addParameter('lineWidth',      1.8,               @(x) isnumeric(x) && isscalar(x) && x > 0);
p.addParameter('fillAlpha',      0.20,              @(x) isnumeric(x) && isscalar(x) && x >= 0 && x <= 1);
p.addParameter('timeRef',        'center',          @(x) ischar(x) || isstring(x));
p.addParameter('excludeOverlap', true,              @(x) islogical(x) && isscalar(x));
p.addParameter('useSiteWeights', true,              @(x) islogical(x) && isscalar(x));
p.addParameter('areaLabel',      '',                @(x) ischar(x) || isstring(x));
p.addParameter('verbose',        true,              @(x) islogical(x) && isscalar(x));
p.parse(varargin{:});
opt = p.Results;

assert(isstruct(GGROUP) && isfield(GGROUP,'comboTable') && ...
    isfield(GGROUP,'timeWindows') && isfield(GGROUP,'meta'), ...
    'GGROUP must be output of build_grouped_alonggc_polygons_allbins.');
assert(isstruct(R_resp) && isfield(R_resp,'meanAct') && isfield(R_resp,'nTrials') && ...
    isfield(R_resp,'timeWindows'), ...
    'R_resp must contain meanAct, nTrials, and timeWindows.');
assert(isstruct(SNRnorm) && all(isfield(SNRnorm, ...
    {'muSpont','muYellowEarly','muYellowLate','muPurpleEarly','muPurpleLate'})), ...
    'SNRnorm must contain muSpont, muYellowEarly/Late, muPurpleEarly/Late.');

nGroups = double(GGROUP.meta.nGroups);
nBins   = size(R_resp.meanAct, 3);

% Use GGROUP time windows if they match R_resp; otherwise rebuild from R_resp.timeWindows
if size(GGROUP.timeWindows, 1) == nBins
    tw = double(GGROUP.timeWindows);
elseif isfield(R_resp, 'timeWindows') && size(R_resp.timeWindows, 1) == nBins
    tw = double(R_resp.timeWindows);
else
    tw = double(GGROUP.timeWindows);
    warning('plot_grouped_gc_td_profiles: time axis length (%d) does not match R_resp bins (%d); using GGROUP time windows.', size(tw,1), nBins);
end
switch lower(char(opt.timeRef))
    case 'start',  t = tw(:,1);
    case 'end',    t = tw(:,2);
    otherwise,     t = mean(tw, 2);
end
t = t(:);

% Per-site normalization constants.
bAll     = double(SNRnorm.muSpont(:));
topMat   = [double(SNRnorm.muYellowEarly(:)), double(SNRnorm.muYellowLate(:)), ...
             double(SNRnorm.muPurpleEarly(:)), double(SNRnorm.muPurpleLate(:))];
muTopAll = max(topMat, [], 2);
scaleAll = muTopAll - bAll;
scaleAll(~isfinite(scaleAll) | scaleAll <= 0) = NaN;

% Quartet map: [1 2 5 6] and [3 4 7 8] per block of 8 stimuli.
nStimFull = numel(Tall);
nBlocks   = floor(nStimFull / 8);
nQuartets = nBlocks * 2;
quartetMembers = zeros(nQuartets, 4);
q = 0;
for bIdx = 0:(nBlocks-1)
    base = 8 * bIdx;
    q = q + 1; quartetMembers(q,:) = base + [1 2 5 6];
    q = q + 1; quartetMembers(q,:) = base + [3 4 7 8];
end

comboT      = GGROUP.comboTable;
siteIdxC    = double(comboT.siteIdx);
quartetIdxC = double(comboT.quartetIdx);
groupIdxC   = double(comboT.groupIdx);
nCombos     = numel(siteIdxC);

useWeights = opt.useSiteWeights && ismember('siteWeight', comboT.Properties.VariableNames);
if useWeights
    siteWeightC = double(comboT.siteWeight);
    siteWeightC(~isfinite(siteWeightC) | siteWeightC <= 0) = 0;
else
    siteWeightC = ones(nCombos, 1);
end

nTrials      = R_resp.nTrials;
perSiteTrials = ~isvector(nTrials);
if isvector(nTrials)
    nTrials = nTrials(:)';  % ensure 1 x nStim
end

requiredVarsQ = ["assignment","overlap"];

% Raw per-combo target and distractor means: [nCombos x nBins].
rawT = nan(nCombos, nBins);
rawD = nan(nCombos, nBins);

if opt.verbose
    fprintf('%s: computing T/D means for %d combos x %d bins...\n', mfilename, nCombos, nBins);
end

for ci = 1:nCombos
    sIdx = siteIdxC(ci);
    qIdx = quartetIdxC(ci);
    if qIdx < 1 || qIdx > nQuartets || sIdx < 1
        continue;
    end

    b  = bAll(sIdx);
    sc = scaleAll(sIdx);
    if ~isfinite(b) || ~isfinite(sc)
        continue;
    end

    stimsQ = quartetMembers(qIdx, :);

    % Classify each of the 4 stimuli as T, D, or neither for this site.
    isTstim = false(4,1);
    isDstim = false(4,1);
    wstim   = zeros(4,1);
    for j = 1:4
        sn = stimsQ(j);
        if sn < 1 || sn > nStimFull || ~isfield(Tall(sn),'T') || ~istable(Tall(sn).T)
            continue;
        end
        Tq = Tall(sn).T;
        if height(Tq) < sIdx || ...
                ~all(ismember(requiredVarsQ, string(Tq.Properties.VariableNames)))
            continue;
        end
        if opt.excludeOverlap && Tq.overlap(sIdx) ~= 0
            continue;
        end
        asg = string(Tq.assignment(sIdx));
        if asg == "background"
            continue;
        end
        if perSiteTrials
            wj = double(nTrials(sIdx, sn));
        else
            wj = double(nTrials(sn));
        end
        if ~isfinite(wj) || wj <= 0
            continue;
        end
        isTstim(j) = (asg == "target");
        isDstim(j) = (asg == "distractor");
        wstim(j)   = wj;
    end

    hasT = any(isTstim & wstim > 0);
    hasD = any(isDstim & wstim > 0);
    if ~hasT && ~hasD
        continue;
    end

    % Normalized response for all bins: reshape to [4 x nBins].
    EX = reshape(double(R_resp.meanAct(sIdx, stimsQ, :)), 4, nBins);
    EY = (EX - b) ./ sc;  % [4 x nBins]

    % Trial-weighted mean T per bin.
    if hasT
        maskT  = isTstim & wstim > 0;
        wT     = wstim(maskT);       % [nT x 1]
        eyT    = EY(maskT, :);       % [nT x nBins]
        validT = isfinite(eyT);
        wtEyT  = wT .* eyT;
        wtEyT(~validT) = 0;
        wsumT  = wT' * validT;       % [1 x nBins]
        okT    = wsumT > 0;
        rawT(ci, okT) = sum(wtEyT(:, okT), 1) ./ wsumT(okT);
    end

    % Trial-weighted mean D per bin.
    if hasD
        maskD  = isDstim & wstim > 0;
        wD     = wstim(maskD);
        eyD    = EY(maskD, :);
        validD = isfinite(eyD);
        wtEyD  = wD .* eyD;
        wtEyD(~validD) = 0;
        wsumD  = wD' * validD;
        okD    = wsumD > 0;
        rawD(ci, okD) = sum(wtEyD(:, okD), 1) ./ wsumD(okD);
    end
end

% Per-group mean (site-weight-optional) and unweighted SEM.
groupMeanT = nan(nGroups, nBins);
groupMeanD = nan(nGroups, nBins);
groupSEMT  = nan(nGroups, nBins);
groupSEMD  = nan(nGroups, nBins);
groupNT    = zeros(nGroups, nBins);
groupND    = zeros(nGroups, nBins);

for g = 1:nGroups
    idx = (groupIdxC == g);
    if ~any(idx)
        continue;
    end
    vT = rawT(idx, :);   % [nCombo_g x nBins]
    vD = rawD(idx, :);
    w  = siteWeightC(idx);

    nT = sum(isfinite(vT), 1);
    nD = sum(isfinite(vD), 1);
    groupNT(g,:) = nT;
    groupND(g,:) = nD;

    if useWeights
        % Weighted mean per bin.
        for bn = 1:nBins
            okT = isfinite(vT(:,bn)) & w > 0;
            okD = isfinite(vD(:,bn)) & w > 0;
            if any(okT)
                groupMeanT(g,bn) = sum(w(okT) .* vT(okT,bn)) / sum(w(okT));
            end
            if any(okD)
                groupMeanD(g,bn) = sum(w(okD) .* vD(okD,bn)) / sum(w(okD));
            end
        end
    else
        groupMeanT(g,:) = mean(vT, 1, 'omitnan');
        groupMeanD(g,:) = mean(vD, 1, 'omitnan');
    end

    % Unweighted SEM.
    sdT = std(vT, 0, 1, 'omitnan');
    sdD = std(vD, 0, 1, 'omitnan');
    semT_row = sdT ./ sqrt(max(nT, 1));
    semD_row = sdD ./ sqrt(max(nD, 1));
    semT_row(nT < 2) = NaN;
    semD_row(nD < 2) = NaN;
    groupSEMT(g,:) = semT_row;
    groupSEMD(g,:) = semD_row;
end

% Optional moving-average smoothing.
smoothW = max(1, round(opt.smoothW));
if smoothW > 1
    groupMeanT = smooth_rows_movmean_omitnan(groupMeanT, smoothW);
    groupMeanD = smooth_rows_movmean_omitnan(groupMeanD, smoothW);
    groupSEMT  = smooth_rows_movmean_omitnan(groupSEMT,  smoothW);
    groupSEMD  = smooth_rows_movmean_omitnan(groupSEMD,  smoothW);
end

% Figure: 2 rows x 4 cols, one subplot per group.
areaLabel = strtrim(char(opt.areaLabel));
if isempty(areaLabel)
    figTitle = 'T/D profiles by growth cone group';
else
    figTitle = sprintf('%s — T/D profiles by growth cone group', areaLabel);
end

nCols = 4;
nRows = ceil(nGroups / nCols);
cT = double(opt.colorT(:)');
cD = double(opt.colorD(:)');

fig = figure('Color','w', 'Name', figTitle, 'NumberTitle','off');
axArr = gobjects(1, nGroups);

for g = 1:nGroups
    ax = subplot(nRows, nCols, g, 'Parent', fig);
    axArr(g) = ax;
    hold(ax, 'on');

    meanT = groupMeanT(g,:);
    meanD = groupMeanD(g,:);
    semT  = groupSEMT(g,:);
    semD  = groupSEMD(g,:);

    % SEM shading (D first so T mean line is drawn on top of it).
    okD = isfinite(meanD) & isfinite(semD);
    if any(okD)
        tv = t(okD)';
        fill(ax, [tv, fliplr(tv)], ...
            [meanD(okD)+semD(okD), fliplr(meanD(okD)-semD(okD))], ...
            cD, 'FaceAlpha', opt.fillAlpha, 'EdgeColor','none', ...
            'HandleVisibility','off');
    end
    okT = isfinite(meanT) & isfinite(semT);
    if any(okT)
        tv = t(okT)';
        fill(ax, [tv, fliplr(tv)], ...
            [meanT(okT)+semT(okT), fliplr(meanT(okT)-semT(okT))], ...
            cT, 'FaceAlpha', opt.fillAlpha, 'EdgeColor','none', ...
            'HandleVisibility','off');
    end

    % Mean lines.
    plot(ax, t, meanD, '-', 'Color', cD, 'LineWidth', opt.lineWidth, 'DisplayName','Distractor');
    plot(ax, t, meanT, '-', 'Color', cT, 'LineWidth', opt.lineWidth, 'DisplayName','Target');

    xline(ax, opt.stimOnsetMs, '--', 'Color',[0.40 0.40 0.40], 'LineWidth',0.8, ...
        'HandleVisibility','off');
    yline(ax, 0, ':', 'Color',[0.65 0.65 0.65], 'LineWidth',0.8, ...
        'HandleVisibility','off');

    % Subplot title with along_GC range and combo count.
    if isfield(GGROUP,'groupSummary') && istable(GGROUP.groupSummary) && ...
            height(GGROUP.groupSummary) >= g
        a0 = double(GGROUP.groupSummary.alongMin(g));
        a1 = double(GGROUP.groupSummary.alongMax(g));
        nC = double(GGROUP.groupSummary.nComb(g));
        if ~isempty(areaLabel)
            ttl = sprintf('%s G%d  [%.2f–%.2f]  n=%d', areaLabel, g, a0, a1, nC);
        else
            ttl = sprintf('G%d  along\_GC [%.2f–%.2f]  n=%d', g, a0, a1, nC);
        end
    else
        ttl = sprintf('Group %d', g);
    end
    title(ax, ttl, 'FontSize', 8);
    xlabel(ax, 'Time (ms)', 'FontSize', 8);
    ylabel(ax, 'Norm. response', 'FontSize', 8);
    box(ax, 'off');
    grid(ax, 'on');

    if g == 1
        legend(ax, 'Location','northwest', 'FontSize',7);
    end
end

sgtitle(fig, figTitle, 'FontSize', 10);

if opt.verbose
    fprintf('%s: done | smoothW=%d | groups=%d\n', mfilename, smoothW, nGroups);
    for g = 1:nGroups
        fprintf('  G%d: %d combos | T peak=%.3g | D peak=%.3g\n', g, ...
            nnz(groupIdxC == g), ...
            max(groupMeanT(g,:),[],'omitnan'), ...
            max(groupMeanD(g,:),[],'omitnan'));
    end
end

F = struct();
F.groupMeanT = groupMeanT;
F.groupMeanD = groupMeanD;
F.groupSEMT  = groupSEMT;
F.groupSEMD  = groupSEMD;
F.groupNT    = groupNT;
F.groupND    = groupND;
F.t          = t;
F.fig        = fig;
F.axes       = axArr;
F.options    = opt;

end

% -------------------------------------------------------------------------
function Ysm = smooth_rows_movmean_omitnan(Y, w)
Ysm = nan(size(Y));
w = max(1, round(w));
if w <= 1, Ysm = Y; return; end
[nRows, nCols] = size(Y);
halfLo = floor((w-1)/2);
halfHi = ceil((w-1)/2);
for r = 1:nRows
    yr = Y(r,:);
    for c = 1:nCols
        v = yr(max(1,c-halfLo):min(nCols,c+halfHi));
        v = v(isfinite(v));
        if ~isempty(v), Ysm(r,c) = mean(v); end
    end
end
end
