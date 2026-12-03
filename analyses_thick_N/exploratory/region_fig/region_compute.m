% region_compute.m
% Fixed-RF-region analysis of the thick2 datasets (monkey N or F).
%
% Design (both monkeys): each stimulus family (ALLMAT col 2) has 3 widths
% (col 3: 1x/2x/3x a base width) x 8 variants. In every family the capsule
% shared by both cue positions is rotated around ONE fixed point, its midpoint,
% which lies L/2 from the cue in every stimulus and is where the family's
% designed V1 array has its RFs. A disk around that midpoint is therefore one
% retinotopic region, at one distance from the cue, where only object width
% changes. Label: col 4 == 2 <=> the capsule through the region is attended.
% Colour (col 8) and cue position (col 5) are crossed within each label.
%
% Unit = recording site x family whose RF centre lies within R_MAX_DEG of the
% family midpoint and that responds visually to the family's stimuli (pooled
% over widths and labels, so the selection cannot favour a width or a label).
%
% Output: <resultsDir>/region_fig/region_cache.mat

if ~exist('MONKEY', 'var'), MONKEY = 'N'; end
% UNIT_MODE 'region' (default): sites with an RF centre within R_MAX_DEG of the
%   family midpoint. 'array': the channels of the array the family was built
%   for (ALLMAT col 2 label; V1 only). For V4 / IT: the labelled array when it
%   belongs to that area, otherwise the array of that area whose median RF lies
%   nearest the midpoint (within ARR_MAX_DEG). Output: region_cache_array.mat
if ~exist('UNIT_MODE', 'var'), UNIT_MODE = 'region'; end
ARR_MAX_DEG = 1.0;
MONKEY = upper(MONKEY);
if MONKEY == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
outDir = fullfile(cfg.resultsDir, 'region_fig');
if ~exist(outDir, 'dir'), mkdir(outDir); end

R_MAX_DEG  = 1.0;            % superset kept in the cache (analysis uses 0.5 deg)
BIN_MS     = 10;
EDGES      = -200:BIN_MS:500;
RESP_WIN   = [40 200];       % visual response window (ms)
BASE_WIN   = [-150 0];
RESP_ALPHA = 1e-3;

%% ---- Metadata ----------------------------------------------------------------
m2   = matfile(fullfile(cfg.monkeyDir, cfg.trialsFile));
A    = m2.ALLMAT;
tbms = double(m2.tb);  tbms = tbms(:)';
Sg   = load(fullfile(cfg.logsDir, cfg.tabFile), 'ALLCOORDS');  AC = Sg.ALLCOORDS;
rf   = load(cfg.rfFile);
xrf  = rf.all_centrex(:);  yrf = rf.all_centrey(:);  szrf = rf.all_szx(:);
ppd  = cfg.pixPerDeg;
okTr = A(:, 9) == 1;                              % correct trials only
nStim = max(A(:, 1));
meta = nan(nStim, 8);
for k = 1:nStim
    r = A(find(A(:,1) == k, 1), :);
    meta(k, :) = r(1:8);
end
fams = unique(meta(:, 2))';
areaNames = {'V1', 'V4', 'IT'};
areaCh    = {cfg.chanV1(:), cfg.chanV4(:), cfg.chanIT(:)};
chArea    = zeros(1024, 1);
for ai = 1:3, chArea(areaCh{ai}) = ai; end

FAM = struct();
for fi = 1:numel(fams)
    ks = find(meta(:, 2) == fams(fi))';
    mids = zeros(3, 2);  L = zeros(3, 1);  geo = struct();
    for c = 1:3
        k1 = ks(find(meta(ks, 3) == c & meta(ks, 5) == 1, 1));   % cue at vertex 1
        k2 = ks(find(meta(ks, 3) == c & meta(ks, 5) == 2, 1));   % cue at vertex 2
        g1 = AC.(sprintf('stim_%d', k1));  g2 = AC.(sprintf('stim_%d', k2));
        P1 = double(g1.s(:)');  P3 = double(g1.t_back(:)');
        mids(c, :) = (P1 + P3) / 2;  L(c) = norm(P3 - P1);
        geo(c).P1 = P1;  geo(c).P3 = P3;                       % shared capsule
        geo(c).P2 = double(g1.t_fig(:)');                       % other arm, cue at P1
        geo(c).P4 = double(g2.t_fig(:)');                       % other arm, cue at P3
        geo(c).width = meta(k1, 7);
    end
    FAM(fi).id    = fams(fi);
    FAM(fi).stims = ks;
    FAM(fi).mid   = mean(mids, 1);            % identical for the 3 widths (checked)
    FAM(fi).midSpreadPx = max(std(mids, 0, 1));
    FAM(fi).L     = L;
    FAM(fi).geo   = geo;
end

%% ---- Candidate units ------------------------------------------------------------
U = struct('ch', {}, 'area', {}, 'fam', {}, 'distDeg', {}, 'rfx', {}, 'rfy', {}, 'rfsz', {}, 'arr', {}, 'arrRule', {});
arrOfCh = ceil((1:1024)' / 64);
ARRMAP = struct('fam', {}, 'area', {}, 'arr', {}, 'rule', {}, 'distDeg', {});
for fi = 1:numel(fams)
    d = hypot(xrf - FAM(fi).mid(1), yrf - FAM(fi).mid(2)) / ppd;
    if strcmpi(UNIT_MODE, 'region')
        for ch = find(d <= R_MAX_DEG & chArea > 0)'
            U(end+1) = struct('ch', ch, 'area', chArea(ch), 'fam', fi, 'distDeg', d(ch), ...
                'rfx', xrf(ch), 'rfy', yrf(ch), 'rfsz', szrf(ch), 'arr', arrOfCh(ch), 'arrRule', "region"); %#ok<SAGROW>
        end
    else
        for ai = 1:3
            arrs = unique(arrOfCh(areaCh{ai}))';
            lab  = fams(fi);
            if any(arrs == lab)
                a = lab;  rule = "label";
            elseif ai > 1
                dm = arrayfun(@(q) hypot(median(xrf(arrOfCh == q), 'omitnan') - FAM(fi).mid(1), ...
                                         median(yrf(arrOfCh == q), 'omitnan') - FAM(fi).mid(2)) / ppd, arrs);
                [dmin, k] = min(dm);
                if dmin > ARR_MAX_DEG, continue; end
                a = arrs(k);  rule = "nearest";
            else
                continue;                                   % V1: only the labelled array
            end
            cc = find(arrOfCh == a & ~isnan(xrf));
            ARRMAP(end+1) = struct('fam', fams(fi), 'area', ai, 'arr', a, 'rule', rule, ...
                'distDeg', hypot(median(xrf(cc)) - FAM(fi).mid(1), median(yrf(cc)) - FAM(fi).mid(2)) / ppd); %#ok<SAGROW>
            for ch = cc'
                U(end+1) = struct('ch', ch, 'area', ai, 'fam', fi, 'distDeg', d(ch), ...
                    'rfx', xrf(ch), 'rfy', yrf(ch), 'rfsz', szrf(ch), 'arr', a, 'arrRule', rule); %#ok<SAGROW>
            end
        end
    end
end
for k = 1:numel(ARRMAP)
    fprintf('[%s] family %d -> %s array %d (%s, median RF %.2f deg from midpoint)\n', MONKEY, ARRMAP(k).fam, ...
        areaNames{ARRMAP(k).area}, ARRMAP(k).arr, ARRMAP(k).rule, ARRMAP(k).distDeg);
end
chNeed = unique([U.ch]);
fprintf('[%s] %d candidate units (site x family), %d channels\n', MONKEY, numel(U), numel(chNeed));

%% ---- Load trial data, 10-ms bins (contiguous blocks of 32 channels) ----------------
m1   = matfile(fullfile(cfg.monkeyDir, cfg.normMUAFile));
nTr  = size(A, 1);
nB   = numel(EDGES) - 1;
binIdx = discretize(tbms, EDGES);
Xb   = zeros(numel(chNeed), nTr, nB, 'single');
blocks = unique(floor((chNeed - 1) / 32));
tic;
for b = blocks
    rng_ = b*32 + (1:32);
    raw  = m1.normMUA(rng_, :, :);                 % 32 x nTr x nT
    keep = ismember(rng_, chNeed);
    raw  = raw(keep, :, :);
    for k = 1:nB
        Xb(ismember(chNeed, rng_(keep)), :, k) = single(mean(raw(:, :, binIdx == k), 3));
    end
end
fprintf('[%s] loaded/binned %d channels in %.0f s\n', MONKEY, numel(chNeed), toc);
tC = (EDGES(1:end-1) + EDGES(2:end))' / 2;

%% ---- Per unit: responsiveness, normalisation, condition traces -------------------
baseM = tC > BASE_WIN(1) & tC < BASE_WIN(2);
respM = tC > RESP_WIN(1) & tC < RESP_WIN(2);
for u = 1:numel(U)
    fi = U(u).fam;
    tr = find(okTr & ismember(A(:,1), FAM(fi).stims));
    x  = double(squeeze(Xb(chNeed == U(u).ch, tr, :)));    % trials x bins
    bl = mean(x(:, baseM), 2);  rs = mean(x(:, respM), 2);
    [~, p] = ttest(rs, bl, 'Tail', 'right');
    b0 = mean(bl);
    mu = movmean(mean(x, 1), 3);
    pk = max(mu(tC > 0 & tC < 300)) - b0;
    U(u).respP   = p;
    U(u).respOK  = p < RESP_ALPHA && pk > 0;
    U(u).base    = b0;
    U(u).peak    = pk;
    U(u).trials  = tr;
    U(u).stim    = A(tr, 1);
    U(u).Xn      = single((x - b0) / max(pk, eps));         % normalised single trials
    % condition means: equal weight per stimulus (balances colour and cue position)
    T = nan(3, nB);  D = nan(3, nB);  nT = zeros(3, 1);
    for c = 1:3
        sT = FAM(fi).stims(meta(FAM(fi).stims, 3) == c & meta(FAM(fi).stims, 4) == 2);
        sD = FAM(fi).stims(meta(FAM(fi).stims, 3) == c & meta(FAM(fi).stims, 4) == 1);
        T(c, :) = mean(cell2mat(arrayfun(@(s) mean(U(u).Xn(U(u).stim == s, :), 1), sT(:), 'UniformOutput', false)), 1);
        D(c, :) = mean(cell2mat(arrayfun(@(s) mean(U(u).Xn(U(u).stim == s, :), 1), sD(:), 'UniformOutput', false)), 1);
        nT(c) = nnz(ismember(U(u).stim, [sT sD]));
    end
    U(u).T = single(T);  U(u).D = single(D);  U(u).nTrWidth = nT;
end
fprintf('[%s] responsive units (R<=%.1f deg): V1 %d, V4 %d, IT %d\n', MONKEY, R_MAX_DEG, ...
    nnz([U.respOK] & [U.area] == 1), nnz([U.respOK] & [U.area] == 2), nnz([U.respOK] & [U.area] == 3));

if strcmpi(UNIT_MODE, 'region'), cacheName = 'region_cache.mat'; else, cacheName = 'region_cache_array.mat'; end
save(fullfile(outDir, cacheName), 'ARRMAP', 'UNIT_MODE', 'U', 'FAM', 'meta', 'tC', 'ppd', 'MONKEY', ...
    'areaNames', 'xrf', 'yrf', 'szrf', 'chArea', 'R_MAX_DEG', 'RESP_WIN', 'BASE_WIN', '-v7.3');
fprintf('[%s] saved %s\n', MONKEY, fullfile(outDir, cacheName));
