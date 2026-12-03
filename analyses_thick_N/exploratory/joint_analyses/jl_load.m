function D = jl_load(M, DS)
% JL_LOAD  Common single-trial inputs for monkey M ('N'/'F') and dataset DS
% ('lines'/'thick2'), used by the error-trial and distance-model analyses.
%
% Correct trials only, 10-ms bins (-200..500 ms), raw normMUA (no baseline or
% day correction applied here). Images = geometry groups (same junction, same
% two arms, same width; colour assignments pooled); role = +1 when the target
% is the canonical arm. aSite(ch, img) = +1/-1: RF on the canonical / other arm
% (lines: Tall assignment, overlap excluded; thick2: sd_cache 'margin' rule).
% dpx(ch, img) = distance of the RF projection from the junction along its arm
% (px); wImg = object width (px).
%
% Binned caches: results_thick/joint_analyses/cache_<M>_<DS>.mat
% (Nilson lines reuses results_thick/saccade_rt/rt_cache_lines.mat).

M = upper(M);
here = fileparts(mfilename('fullpath'));
repo = fullfile(here, '..', '..', '..');
addpath(genpath(fullfile(repo, 'core')), genpath(fullfile(repo, 'utils')), repo);
cfgL = config();
capsRoot = fileparts(cfgL.dataRoot);
outDir = fullfile(capsRoot, 'results_thick', 'joint_analyses');
if ~exist(outDir, 'dir'), mkdir(outDir); end
matDir = fullfile(capsRoot, 'data', 'data_mat');
areaNames = {'V1', 'V4', 'IT'};
if M == 'N', monkeyDir = fullfile(cfgL.dataRoot, 'Mr Nilson'); dayCol = 11; else, monkeyDir = fullfile(cfgL.dataRoot, 'Figaro'); dayCol = 10; end

switch DS
    case 'lines'
        m2 = matfile(fullfile(monkeyDir, 'ObjAtt_lines_MUA_trials.mat'));
        A = m2.ALLMAT;  tbms = double(m2.tb);  tbms = tbms(:)';
        Sit = load(fullfile(matDir, sprintf('Tall_IT_lines_%s.mat', M)), 'ALLCOORDS');  AC = Sit.ALLCOORDS;
        nStim = max(A(:, 1));  nCh = 1024;
        Wst = zeros(nCh, nStim);  along = nan(nCh, nStim);  SNRch = nan(nCh, 1);  chArea = zeros(nCh, 1);
        R3 = load_capsules_struct_exclusion_aware(fullfile(matDir, sprintf('SNR_capsules_%s_d12.mat', M)), string(M), 'cfg', cfgL);
        for ai = 1:3
            St = load(fullfile(matDir, sprintf('Tall_%s_lines_%s.mat', areaNames{ai}, M)));
            Tall = St.(['Tall_' areaNames{ai}]);
            if ai == 1, rows = (1:512)'; else, rows = St.RFrange(:); end
            chArea(rows) = ai;
            for k = 1:nStim
                T = Tall(k).T;  assert(Tall(k).stimNum == k);
                ok = T.inBounds & ~T.overlap;
                Wst(rows(ok & T.assignment == "target"), k) = 1;
                Wst(rows(ok & T.assignment == "distractor"), k) = -1;
                along(rows(ok), k) = T.along(ok);
            end
            R = R3;  R.meanAct = R3.meanAct(rows, :, :);  R.meanSqAct = R3.meanSqAct(rows, :, :);
            if ismatrix(R3.nTrials) && size(R3.nTrials, 1) >= max(rows), R.nTrials = R3.nTrials(rows, :); end
            sr = (1:numel(rows))';
            SN = compute_snr_per_color_sites(R, Tall, sr, 'Verbose', false);
            SNRch(rows) = max([double(SN.yellowEarly(sr)), double(SN.yellowLate(sr)), ...
                               double(SN.purpleEarly(sr)), double(SN.purpleLate(sr))], [], 2, 'omitnan');
        end
        G = nan(nStim, 6);
        for k = 1:nStim
            g = AC.(sprintf('stim_%d', k));
            G(k, :) = double([g.s(:)' g.t_fig(:)' g.t_back(:)']);
        end
        if M == 'N', cacheFile = fullfile(capsRoot, 'results_thick', 'saccade_rt', 'rt_cache_lines.mat');
        else,        cacheFile = fullfile(outDir, sprintf('cache_%s_lines.mat', M)); end
        if ~isfile(cacheFile)
            [X, tC, rowsTr] = bin_trials(fullfile(monkeyDir, 'ObjAtt_lines_normMUA.mat'), find(A(:, 9) == 1), tbms, nCh);
            save(cacheFile, 'X', 'tC', 'rowsTr', '-v7.3');
        else
            load(cacheFile, 'X', 'tC', 'rowsTr');
        end
        trRows = rowsTr(:);

    case 'thick2'
        if M == 'N', cfgT = config_thick(); else, cfgT = config_thick_F(); end
        C = load(fullfile(cfgT.resultsDir, 'signed_decoder', 'sd_cache.mat'), ...
            'X', 'TR', 'tC', 'meta', 'Wmargin', 'alongFrac', 'SNRch', 'chArea', 'G');
        m2 = matfile(fullfile(cfgT.monkeyDir, cfgT.trialsFile));  A = m2.ALLMAT;
        X = C.X;  tC = C.tC;  trRows = C.TR.row(:);  Wst = double(C.Wmargin);
        SNRch = C.SNRch;  chArea = C.chArea;  G = C.G;  nStim = size(G, 1);  nCh = size(X, 1);
        armLen = [vecnorm(G(:, 3:4) - G(:, 1:2), 2, 2), vecnorm(G(:, 5:6) - G(:, 1:2), 2, 2)];
        along = nan(nCh, nStim);
        for k = 1:nStim
            on = Wst(:, k) == 1;   along(on, k) = C.alongFrac(on, k) * armLen(k, 1);
            on = Wst(:, k) == -1;  along(on, k) = C.alongFrac(on, k) * armLen(k, 2);
        end
end
nB = numel(tC);

%% images, roles, canonical-arm assignment, distance
wid = nan(nStim, 1);  for k = 1:nStim, wid(k) = A(find(A(:, 1) == k, 1), 7); end
armA = G(:, 3:4);  armB = G(:, 5:6);
swap = armA(:, 1) > armB(:, 1) | (armA(:, 1) == armB(:, 1) & armA(:, 2) > armB(:, 2));
canon = armA;  canon(swap, :) = armB(swap, :);  other = armB;  other(swap, :) = armA(swap, :);
key = round([G(:, 1:2) canon other wid]);
[~, firstK, img] = unique(key, 'rows');  nImg = max(img);
role = ones(nStim, 1);  role(swap) = -1;
nRoles = accumarray([img (role > 0) + 1], 1, [nImg 2]);
assert(all(nRoles(:) >= 1), '%s %s: every image needs stimuli in both roles.', M, DS);
aSite = zeros(nCh, nImg);  dpx = nan(nCh, nImg);
for q = 1:nImg
    ks = find(img == q);
    V = Wst(:, ks) .* role(ks)';
    agree = all(V == V(:, 1), 2) & V(:, 1) ~= 0;
    aSite(agree, q) = V(agree, 1);
    dpx(agree, q) = mean(along(agree, ks), 2, 'omitnan');
end
wImg = wid(firstK);

D = struct('M', M, 'DS', DS, 'X', X, 'tC', tC(:), 'nB', nB, 'trRows', trRows, 'A', A, ...
    'stimTr', A(trRows, 1), 'dayTr', A(trRows, dayCol), 'dayCol', dayCol, 'nStim', nStim, ...
    'img', img, 'role', role, 'nImg', nImg, 'aSite', aSite, 'dpx', dpx, 'wImg', wImg, ...
    'SNRch', SNRch, 'chArea', chArea, 'areaNames', {areaNames}, 'G', G, 'monkeyDir', monkeyDir, ...
    'outDir', outDir);
fprintf('[%s %s] %d correct trials, %d stimuli -> %d images, widths %s\n', M, DS, numel(trRows), ...
    nStim, nImg, mat2str(unique(wImg)'));
end

function [X, tC, tr] = bin_trials(normFile, tr, tbms, nCh)
m1 = matfile(normFile);
EDGES = -200:10:500;  nB = numel(EDGES) - 1;  binIdx = discretize(tbms, EDGES);
X = zeros(nCh, numel(tr), nB, 'single');  t0 = tic;
for b = 0:(nCh / 32 - 1)
    rr = b*32 + (1:32);
    raw = m1.normMUA(rr, :, :);  raw = raw(:, tr, :);
    for kb = 1:nB, X(rr, :, kb) = single(mean(raw(:, :, binIdx == kb), 3)); end
    fprintf('  chunk %d/%d (%.0f s)\n', b + 1, nCh / 32, toc(t0));
end
tC = (EDGES(1:end-1) + EDGES(2:end))' / 2;
end
