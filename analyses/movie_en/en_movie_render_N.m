function M = en_movie_render_N(varargin)
%EN_MOVIE_RENDER_N Attention movie coloured by elastic-net decoder weights.
%
% Same projection, KNN pooling and colour scheme as the existing Nilson
% lines attention movies (compute_projected_delta_points_allbins +
% make_post_affine_attention_movie), but every point carries the
% sliding-window decoder weight of its site (en_movie_compute_N) instead of
% the per-quartet T - D. Positive weight (T > D) is drawn on the target arm,
% negative on the distractor arm, as before.
%
% Value = 'weight' : sliding-average standardised decoder weight (maStd)
% Value = 'td'     : same sites and windows, sliding-average per-site T - D
%                    (one value per site, for a like-for-like comparison)

p = inputParser;
p.addParameter('Monkey', 'N', @(x) any(strcmp(x, {'N', 'F'})));
p.addParameter('Area', 'V1', @(x) any(strcmp(x, {'V1', 'V4', 'IT'})));
p.addParameter('Value', 'weight', @(x) any(strcmp(x, {'weight', 'td', 'tdq', 'contrib', 'contribfix'})));
% 'tdq'     : T - D of each site in each quartet (position-specific, as the original movies)
% 'contrib' : sliding-average raw weight x tdq = the site's contribution to the decoder's
%             T - D score at that position (positive = helps the read-out)
% 'contribfix' (2026-12-02): fixed late-window weight (Pieter's 300-500 ms fit,
%             R.pieterLateCoefficient) x tdq. Linear in T - D, so no squared-noise
%             bias at visual onset; timing set by the T - D window only.
p.addParameter('EnFile', '', @(x) ischar(x) || isstring(x));
p.addParameter('K', [], @(x) isempty(x) || (isnumeric(x) && isscalar(x))); % default 500, IT 50 (as the old movies)
p.addParameter('ExampleStimulus', 38, @(x) isnumeric(x) && isscalar(x));
p.addParameter('PreQuantilePct', 99.98, @(x) isnumeric(x) && isscalar(x));
p.addParameter('CMaxPostPct', 95, @(x) isnumeric(x) && isscalar(x));
p.addParameter('FallbackThrFrac', 0.10, @(x) isnumeric(x) && isscalar(x));
p.addParameter('FrameRate', 10, @(x) isnumeric(x) && isscalar(x));
p.addParameter('Scale', 'old', @(x) any(strcmp(x, {'old', 'late'})));
% 'old' : red at the pre-stimulus threshold, white at 8x it (as the old movies)
% 'late': same visibility threshold, but white only at the late-window p95
p.addParameter('RenderMovie', true, @(x) islogical(x) && isscalar(x));
p.addParameter('MABins', [], @(x) isempty(x) || (isnumeric(x) && isscalar(x) && x >= 1));
% MABins: sliding-window length in 10-ms bins (default: the one stored in EnFile, 8)
p.parse(varargin{:});
opt = p.Results;

PP = en_paths(opt.Monkey);
outDir = PP.outDir;
enFile = char(opt.EnFile);
if isempty(enFile)
    enFile = fullfile(outDir, sprintf('en_timeresolved_%s_bin10_ma8_insample.mat', opt.Monkey));
end
S = load(enFile, 'EN');
EN = S.EN;
R = EN.(opt.Area);
[~, enTag] = fileparts(enFile);
enTag = strrep(enTag, sprintf('en_timeresolved_%s_', opt.Monkey), '');
if ~isempty(opt.MABins) && opt.MABins ~= EN.maBins
    % other sliding-window length: re-average the stored per-bin weights
    L = opt.MABins;
    nB = size(EN.binWin, 1);
    nMA = nB - L + 1;
    R.maStd = zeros(size(R.Bstd, 1), nMA);
    for f = 1:nMA
        R.maStd(:, f) = mean(R.Bstd(:, f:f + L - 1), 2);
    end
    enTag = strrep(enTag, sprintf('ma%d', EN.maBins), sprintf('ma%d', L));
    EN.maBins = L;
    EN.maWin = [EN.binWin(1:nMA, 1), EN.binWin(L:nB, 2)];
end

%% Geometry (same sources as the existing movies)
GG = en_geometry(opt.Monkey, opt.Area);
Tall = GG.Tall;
ALLCOORDS = GG.ALLCOORDS;
RTAB384 = GG.ALLTAB;
globalRows = GG.globalRows;
nSites = numel(globalRows);
siteRows = (1:nSites)';
assert(isequal(globalRows(R.siteIndexLocal), R.siteIndexGlobal), ...
    'Decoder site indices do not match the geometry rows.');

% one-bin response struct only to obtain point positions and validity
R3 = GG.R3;
SNRnorm = compute_snr_per_color_sites(R3, Tall, siteRows, 'Verbose', false);
Rg = R3;
Rg.meanAct = R3.meanAct(:, :, end);
Rg.meanSqAct = R3.meanSqAct(:, :, end);
Rg.timeWindows = R3.timeWindows(end, :);

decMask = false(nSites, 1);
decMask(R.siteIndexLocal) = true;
GEO = compute_projected_delta_points_allbins( ...
    opt.ExampleStimulus, Tall, ALLCOORDS, RTAB384, Rg, SNRnorm, ...
    'siteRange', siteRows', 'excludeOverlap', true, 'stimIdx', 1:numel(Tall), ...
    'sigSiteMask', decMask, 'verbose', false);
g = GEO.bins(1);
if isempty(opt.K)
    % Nilson: K of the existing movies (V1/V4 500, IT 50). Figaro has far fewer
    % points, so K keeps the same fraction of points as the Nilson movie of that
    % area (V1 500 of 16286, V4 500 of 7582) and IT stays at 50.
    kFrac = struct('V1', 500 / 16286, 'V4', 500 / 7582);
    if strcmp(opt.Area, 'IT')
        opt.K = 50;
    elseif strcmp(opt.Monkey, 'N')
        opt.K = 500;
    else
        opt.K = max(10, round(kFrac.(opt.Area) * numel(g.delta)));
    end
end
fprintf('%s: %d projected points from %d decoder sites, K = %d\n', ...
    opt.Area, numel(g.delta), numel(unique(g.siteIdx)), round(opt.K));

%% Values per frame
switch opt.Value
    case 'weight'
        V = R.maStd;
        label = 'enweight';
    case 'td'
        nMA = size(R.maStd, 2);
        V = zeros(size(R.maStd));
        for f = 1:nMA
            V(:, f) = mean(R.tdBin(:, f:f + EN.maBins - 1), 2, 'omitnan');
        end
        label = 'td';
    case {'tdq', 'contrib', 'contribfix'}
        % per site x quartet values (en_tdq_N), same sliding window
        Q = en_tdq_N(opt.Area, opt.Monkey);
        assert(isequal(Q.siteIndexLocal, R.siteIndexLocal), 'Site order mismatch.');
        nMA = size(R.maStd, 2);
        Vq = zeros(size(Q.td, 1), size(Q.td, 2), nMA);
        for f = 1:nMA
            Vq(:, :, f) = mean(Q.td(:, :, f:f + EN.maBins - 1), 3);
        end
        label = 'tdq';
        if strcmp(opt.Value, 'contrib')
            % raw weight x T - D = the site's share of the decoder's T - D score
            wMA = zeros(size(R.Braw, 1), nMA);
            for f = 1:nMA
                wMA(:, f) = mean(R.Braw(:, f:f + EN.maBins - 1), 2);
            end
            Vq = Vq .* reshape(wMA, size(wMA, 1), 1, nMA);
            label = 'contrib';
        elseif strcmp(opt.Value, 'contribfix')
            wFix = double(R.pieterLateCoefficient(:));
            assert(numel(wFix) == size(Vq, 1), 'Late coefficient length does not match the sites.');
            Vq = Vq .* wFix;
            label = 'contribfix';
        end
end

nF = numel(EN.maWin(:, 1));
decOf = zeros(nSites, 1);
decOf(R.siteIndexLocal) = 1:numel(R.siteIndexLocal);
pointDec = decOf(double(g.siteIdx));
OUT = struct();
OUT.meta = struct('timeWindows', EN.maWin, 'nFrames', nF, ...
    'value', opt.Value, 'enFile', enFile);
bins = repmat(g, nF, 1);
if any(strcmp(opt.Value, {'tdq', 'contrib', 'contribfix'}))
    pointLin = sub2ind(size(Vq, [1 2]), pointDec, double(g.quartetIdx));
    Vflat = reshape(Vq, [], nF);
    for f = 1:nF
        bins(f).timeBin = f;
        bins(f).timeWindow = EN.maWin(f, :);
        bins(f).delta = single(Vflat(pointLin, f));
    end
else
    valByLocal = nan(nSites, size(V, 2));
    valByLocal(R.siteIndexLocal, :) = V;
    for f = 1:nF
        bins(f).timeBin = f;
        bins(f).timeWindow = EN.maWin(f, :);
        bins(f).delta = single(valByLocal(double(g.siteIdx), f));
    end
end
OUT.bins = bins;

%% Colour scale: threshold from pre-stimulus frames, as in the old movies
Vpre = [];
Vpost = [];
for f = 1:nF
    [~, ~, vS, st] = smooth_post_affine_bin_knn(bins(f), round(opt.K), false, []);
    v = routeByStream(vS, st);
    if EN.maWin(f, 2) <= 0
        Vpre = [Vpre; v(:)]; %#ok<AGROW>
    elseif EN.maWin(f, 1) >= 300
        Vpost = [Vpost; v(:)]; %#ok<AGROW>
    end
end
cMax = prctile(Vpost, opt.CMaxPostPct);
thr = prctile(Vpre, opt.PreQuantilePct);
thrSource = sprintf('pre-stimulus p%.2f', opt.PreQuantilePct);
if ~(isfinite(thr) && thr > 1e-3 * cMax)
    thr = opt.FallbackThrFrac * cMax;
    thrSource = sprintf('%.2f x post p%d (pre-stimulus values ~0)', ...
        opt.FallbackThrFrac, opt.CMaxPostPct);
end
fprintf('%s %s: threshold %.4g (%s), cMax %.4g\n', opt.Area, label, thr, thrSource, cMax);

redAt = thr;
scaleTag = '';
if strcmp(opt.Scale, 'late')
    redAt = max(thr, cMax / 8);
    scaleTag = '_latescale';
end
outMovie = fullfile(outDir, sprintf('%s_attention_%s_%s_%s_K%d_stim%03d%s.mp4', ...
    opt.Area, label, opt.Monkey, enTag, round(opt.K), opt.ExampleStimulus, scaleTag));
M = struct('outMovie', outMovie, 'threshold', thr, 'redAt', redAt, 'scale', opt.Scale, ...
    'thresholdSource', thrSource, ...
    'cMax', cMax, 'OUT', OUT, 'ALLCOORDS', ALLCOORDS, 'RTAB384', RTAB384, ...
    'K', round(opt.K), 'ExampleStimulus', opt.ExampleStimulus);
if opt.RenderMovie
    make_post_affine_attention_movie( ...
        outMovie, opt.ExampleStimulus, ALLCOORDS, RTAB384, OUT, ...
        'K', round(opt.K), 'siteWeightsByIndex', [], ...
        'alphaFullAt', thr, 'colorRedAt', redAt, 'cMaxFixed', cMax, ...
        'markerSize', 8, 'alpha', 0.30, 'bgColor', [0.5 0.5 0.5], ...
        'cLow', [0.5 0.5 0.5], 'cHigh', [0.85 0.05 0.05], ...
        'hotScale', true, 'colorHotMaxFactor', 8.0, 'hardAlphaCutoff', true, ...
        'timeLabelRef', 'center', 'stimOnsetMs', 0, ...
        'frameRate', opt.FrameRate, 'quality', 95, 'enforceK', false, ...
        'verbose', true);
end
end

function V = routeByStream(vSigned, stream)
% same routing as plot_post_affine_knn_frame
V = abs(vSigned);
V(stream == 1) = max(0, vSigned(stream == 1));
V(stream == 2) = max(0, -vSigned(stream == 2));
end
