% extract_err_F.m
% Re-extract Figaro ERROR trials (absent from the extracted files) from the raw
% Gemini recordings, replicating Paolo's extract_MUA_v2 + norm_MUA.
% Set DS = 'lines' / 'thick2'.
%
% Raw format (verified on 20240402 B1): NSx 3.0, one sample per packet
% (1 B header, 8 B timestamp in ns, 4 B npoints = 1, then nCh x int16).
%   NSP-instance<i>: 16 analog inputs; ainp1 = trial signal, ainp15 = diode.
%   Hub<h>-instance<i>: 256 neural channels, partition p = h + 2(i-1).
% Trial onsets: v2 rule on the NSP (smooth(ainp1,100), diff > 300, 5-ms
% refractory); stimulus onset = first diode sample > 1e4 after trial onset.
% Hub windows use the same sample index as the NSP of that instance, as v2
% (timestamp alignment is ~34 samples off: the hub and NSP clocks differ).
% v2 indices refer to openNSx's clock-drift-corrected arrays (openNSx inserts
% or removes |K| samples evenly, K = round((rate_PTP/Fs - 1) * nSamples),
% per file); indices are mapped NSP raw -> corrected -> hub raw with the same
% arithmetic (drift_map). Windows are padded by PAD_S on each side, filtered exactly as v2 (bandpass 500-5000 Hz,
% rectify, 200 Hz low-pass, 50/60 Hz + 4 harmonics notches; all filtfilt at
% 30 kHz), cut to -200..499 ms and downsampled x30. Channel order: partitions
% 1..4 stacked, each permuted by mapping(instance block), as in v2/collect_v2.
% Normalisation: norm_MUA per channel x day, (x - base) / maxSignal; base and
% maxSignal are recovered exactly from ALLMUA = maxSignal * normMUA + base on
% a few correct trials per day.
% Validation: VAL_PER_BLOCK correct trials per block are re-extracted too and
% compared with ALLMUA and normMUA.
%
% Output: results_thick/joint_analyses/err_F_<DS>.mat
%   Xb (1024 x nErr x 70, 10-ms bins of normalised MUA), errStim, errDay,
%   val (validation correlations / ratios).

if ~exist('DS', 'var'), DS = 'lines'; end
if ~exist('TEST', 'var'), TEST = false; end   % TEST: first block, 2 error trials
if ~exist('EXPORT', 'var'), EXPORT = false; end
% EXPORT: instead of err_F_<DS>.mat, write the error trials in Paolo's format
% next to the correct-trial file (for Pieter, 2026-12-01):
%   data/Figaro/ObjAtt_lines_MUA_trials[_thick2]_errors.mat : ALLMUA (1024 x nErr x 700,
%     raw MUA, same filtering/alignment as v2), ALLMAT ([MAT day] as collect_MUA_v2,
%     col 9 = -1 = saccade into the distractor-target window), tb, errBlock, errTrialInBlock
%   data/Figaro/ObjAtt_lines_normMUA[_thick2]_errors.mat : normMUA (same per channel x day
%     normalisation as the correct-trial normMUA file)
PAD_S = 0.5;  VAL_PER_BLOCK = 3;
Fs = 30000;  pre = 0.2;  post = 0.5;  nWin = round(Fs * (pre + post));  nPad = round(Fs * PAD_S);
rawRoot = '//vs03/vs03-vandc-2/Object_attention/Shapes/monkeyF/';
logRoot = [rawRoot '_logs/'];
here = fileparts(mfilename('fullpath'));
capsRoot = fullfile(here, '..', '..', '..', '..');
outDir = fullfile(capsRoot, 'results_thick', 'joint_analyses');
tmpDir = fullfile(tempdir, ['errF_nsp_' DS]);  if ~exist(tmpDir, 'dir'), mkdir(tmpDir); end
switch DS
    case 'lines'
        blocks = {'20240402', 1:3; '20240404', 1:4; '20240405', 1:3};
        logFmt = 'ObjAtt_lines_monkeyF_%s_B%d.mat';
        trialsFile = fullfile(capsRoot, 'data', 'Figaro', 'ObjAtt_lines_MUA_trials.mat');
        normFile   = fullfile(capsRoot, 'data', 'Figaro', 'ObjAtt_lines_normMUA.mat');
    case 'thick2'
        blocks = {'20240409', 1:5; '20240410', 1:3};
        logFmt = 'ObjAtt_lines_monkeyF_thick2_%s_B%d.mat';
        trialsFile = fullfile(capsRoot, 'data', 'Figaro', 'ObjAtt_lines_MUA_trials_thick2.mat');
        normFile   = fullfile(capsRoot, 'data', 'Figaro', 'ObjAtt_lines_normMUA_thick2.mat');
end
Mp = load('//vs03/vs03-vandc-1/Latents/Passive_Fixation/monkeyN/_logs/1024chns_mapping_20220105.mat', 'mapping');
mapping = Mp.mapping(:);

% v2 filters
N = 2;  Fn = Fs / 2;
[Bb, Ab] = butter(N, [500 5000] / Fn);
[Bl, Al] = butter(N, 200 / Fn, 'low');
notch = cell(10, 2);
for i = 1:5
    [notch{i, 1}, notch{i, 2}] = butter(N, [(50*i-5) (50*i+5)] / Fn, 'stop');
    [notch{5+i, 1}, notch{5+i, 2}] = butter(N, [(60*i-5) (60*i+5)] / Fn, 'stop');
end
mua = @(S) mua_v2(S, Bb, Ab, Bl, Al, notch);

m2 = matfile(trialsFile);  ALLMAT = m2.ALLMAT;
errMUA = {};  errStim = [];  errDay = [];  valMUA = {};  valRow = [];
errMAT = [];  errBlock = [];  errTrialInBlock = [];
rowPos = 0;  t00 = tic;
if TEST, blocks = {blocks{1, 1}, blocks{1, 2}(1)}; end
for di = 1:size(blocks, 1)
    for b = blocks{di, 2}
        dt = blocks{di, 1};
        L = load([logRoot sprintf(logFmt, dt, b)], 'MAT');  MAT = L.MAT;
        isC = MAT(:, end) > 0;  isE = MAT(:, end) == -1;
        cIdx = find(isC);  vSel = cIdx(round(linspace(1, numel(cIdx), VAL_PER_BLOCK)));
        if TEST, eI = find(isE, 2); isE(:) = false; isE(eI) = true; end
        want = [find(isE); vSel];
        blk = struct();
        for inst = 1:2
            nspSrc = sprintf('%s%s/Block_%d/NSP-instance%d_B%03d.ns6', rawRoot, dt, b, inst, b);
            nspLoc = fullfile(tmpDir, sprintf('NSP%d.ns6', inst));
            copyfile(nspSrc, nspLoc);
            [ts, ch1, ch15] = read_nsp(nspLoc);
            nspMap = drift_map(ts(1), ts(end), numel(ts), Fs);
            temp = smooth(double(ch1), 100);
            tt = 1 + find(diff(temp) > 300);
            it = [1; diff(tt) > Fs / 200];
            Trials = tt(it > 0);
            assert(numel(Trials) == size(MAT, 1), '%s B%d inst%d: %d trials vs %d logged', dt, b, inst, numel(Trials), size(MAT, 1));
            onIdx = zeros(numel(want), 1);
            for k = 1:numel(want)
                tr = want(k);
                f = find(abs(double(ch15(Trials(tr):Trials(tr) + Fs * (pre + post) - 1))) > 1e4, 1);
                if isempty(f), f = 0; end
                onIdx(k) = nspMap.raw2open(Trials(tr) + f);    % v2: Trials + dio_onset, corrected index
            end
            for hub = 1:2
                p = hub + 2 * (inst - 1);
                hubFile = sprintf('%s%s/Block_%d/Hub%d-instance%d_B%03d.ns6', rawRoot, dt, b, hub, inst, b);
                fid = fopen(hubFile, 'r', 'ieee-le');
                [hdr, nCh, nPk] = nsx_layout(fid);
                pk = 13 + 2 * nCh;
                fseek(fid, hdr + 1, 'bof');  tsF = fread(fid, 1, 'uint64=>uint64');
                fseek(fid, hdr + (nPk - 1) * pk + 1, 'bof');  tsL = fread(fid, 1, 'uint64=>uint64');
                hubMap = drift_map(tsF, tsL, nPk, Fs);
                if TEST, fprintf('  inst%d hub%d: NSP K=%d, hub K=%d\n', inst, hub, nspMap.K, hubMap.K); end
                Y = nan(nCh, numel(want), nWin / 30);
                for k = 1:numel(want)
                    j = hubMap.open2raw(onIdx(k));
                    j0 = j - round(Fs * pre) - nPad;
                    fseek(fid, hdr + (j0 - 1) * pk, 'bof');
                    raw = fread(fid, [pk, nWin + 2 * nPad], 'uint8=>uint8');
                    tsW = typecast(reshape(raw(2:9, :), [], 1), 'uint64');
                    dts = diff(double(tsW));
                    assert(max(dts) < 2.5 * 33333, 'Gap in hub timestamps (%s B%d p%d trial %d)', dt, b, p, want(k));
                    S = double(reshape(typecast(reshape(raw(14:end, :), [], 1), 'int16'), nCh, []))';
                    Mf = mua(S);                                     % samples x channels
                    seg = Mf(nPad + (1:nWin), :);
                    Y(:, k, :) = permute(seg(1:30:end, :), [2 3 1]); % downsample(...,30)
                end
                fclose(fid);
                mi = mapping((inst - 1) * 256 + (1:256)) - (inst - 1) * 256;
                blk.(sprintf('p%d', p)) = Y(mi, :, :);
            end
        end
        Yall = cat(1, blk.p1, blk.p2, blk.p3, blk.p4);           % 1024 x nWant x 700
        nE = sum(isE);
        errMUA{end+1} = Yall(:, 1:nE, :); %#ok<SAGROW>
        errStim = [errStim; MAT(isE, 1)]; %#ok<AGROW>
        errDay  = [errDay; repmat(di, nE, 1)]; %#ok<AGROW>
        errMAT  = [errMAT; MAT(isE, :) repmat(di, nE, 1)]; %#ok<AGROW>
        errBlock = [errBlock; repmat(b, nE, 1)]; %#ok<AGROW>
        errTrialInBlock = [errTrialInBlock; find(isE)]; %#ok<AGROW>
        % validation trials -> their ALLMAT rows (blocks are concatenated in order)
        [~, vPos] = ismember(vSel, cIdx);
        valMUA{end+1} = Yall(:, nE + 1:end, :); %#ok<SAGROW>
        valRow = [valRow; rowPos + vPos(:)]; %#ok<AGROW>
        assert(isequal(ALLMAT(rowPos + vPos(:), 1), MAT(vSel, 1)), 'ALLMAT row mapping failed');
        rowPos = rowPos + numel(cIdx);
        fprintf('%s B%d: %d errors + %d validation trials (%.0f s)\n', dt, b, nE, numel(vSel), toc(t00));
    end
end
assert(TEST || rowPos == size(ALLMAT, 1), 'Blocks do not cover ALLMAT');
errMUA = cat(2, errMUA{:});  valMUA = cat(2, valMUA{:});

%% normalisation parameters (per channel x day) from ALLMUA vs normMUA
m1 = matfile(normFile);  tb = double(m2.tb(1, :));
days = unique(ALLMAT(:, 10))';
base = nan(1024, numel(days));  gain = base;
for d = days
    rr = find(ALLMAT(:, 10) == d);  rr = rr(round(linspace(1, numel(rr), 4)));
    rawA = zeros(1024, numel(rr), numel(tb));  nrm = rawA;
    for i = 1:numel(rr)
        rawA(:, i, :) = m2.ALLMUA(:, rr(i), :);  nrm(:, i, :) = m1.normMUA(:, rr(i), :);
    end
    for ch = 1:1024
        y = reshape(rawA(ch, :, :), [], 1);  x = reshape(nrm(ch, :, :), [], 1);  ok = isfinite(x) & isfinite(y);
        if sum(ok) < 10, continue; end
        c = [x(ok) ones(sum(ok), 1)] \ y(ok);  gain(ch, d) = c(1);  base(ch, d) = c(2);
    end
end

%% validation against ALLMUA / normMUA
val = struct('row', valRow, 'r', nan(1024, numel(valRow)), 'ratio', nan(1024, numel(valRow)), 'rNorm', nan(1024, numel(valRow)));
for i = 1:numel(valRow)
    A0 = squeeze(m2.ALLMUA(:, valRow(i), :));  N0 = squeeze(m1.normMUA(:, valRow(i), :));
    V = squeeze(valMUA(:, i, :));  d = ALLMAT(valRow(i), 10);
    Vn = (V - base(:, d)) ./ gain(:, d);
    for ch = 1:1024
        val.r(ch, i) = corr(A0(ch, :)', V(ch, :)', 'rows', 'complete');
        val.ratio(ch, i) = median(V(ch, :) ./ A0(ch, :), 'omitnan');
        val.rNorm(ch, i) = corr(N0(ch, :)', Vn(ch, :)', 'rows', 'complete');
    end
end
fprintf('\nValidation (%d trials x 1024 ch): raw r median %.4f (5th pct %.4f), amplitude ratio median %.4f, norm r median %.4f\n', ...
    numel(valRow), median(val.r(:), 'omitnan'), prctile(val.r(:), 5), median(val.ratio(:), 'omitnan'), median(val.rNorm(:), 'omitnan'));

%% normalise and bin error trials
errNorm = (errMUA - reshape(base(:, errDay), 1024, [], 1)) ./ reshape(gain(:, errDay), 1024, [], 1);
if EXPORT
    assert(size(errMAT, 2) == size(ALLMAT, 2), 'ALLMAT column mismatch');
    ALLMUA = errMUA;  ALLMAT = errMAT;  tb = m2.tb;  %#ok<NASGU>
    [~, nm] = fileparts(trialsFile);  if TEST, nm = [nm '_TEST']; end
    save(fullfile(fileparts(trialsFile), [nm '_errors.mat']), 'ALLMUA', 'ALLMAT', 'tb', 'errBlock', 'errTrialInBlock', 'val', '-v7.3');
    normMUA = errNorm;  %#ok<NASGU>
    [~, nm] = fileparts(normFile);  if TEST, nm = [nm '_TEST']; end
    save(fullfile(fileparts(normFile), [nm '_errors.mat']), 'normMUA', 'ALLMAT', 'tb', '-v7.3');
    fprintf('Exported %d error trials (%.0f min)\n', size(ALLMAT, 1), toc(t00) / 60);
    return
end
EDGES = -200:10:500;  binIdx = discretize(tb, EDGES);  nB = numel(EDGES) - 1;
Xb = zeros(1024, size(errNorm, 2), nB, 'single');
for kb = 1:nB, Xb(:, :, kb) = single(mean(errNorm(:, :, binIdx == kb), 3)); end
if TEST, outName = sprintf('err_F_%s_TEST.mat', DS); else, outName = sprintf('err_F_%s.mat', DS); end
save(fullfile(outDir, outName), 'Xb', 'errStim', 'errDay', 'val', 'base', 'gain', 'PAD_S', '-v7.3');
fprintf('Saved err_F_%s.mat (%d error trials, %.0f min)\n', DS, numel(errStim), toc(t00) / 60);

%% ---------------------------------------------------------------------------------
function M = mua_v2(S, Bb, Ab, Bl, Al, notch)
M = filtfilt(Bb, Ab, S);
M = filtfilt(Bl, Al, abs(M));
for i = 1:size(notch, 1), M = filtfilt(notch{i, 1}, notch{i, 2}, M); end
end

function D = drift_map(tsFirst, tsLast, L, Fs)
% openNSx (code_utils_v2) clock-drift alignment for one-sample-per-packet files:
% K samples added (K > 0: last sample of each of the first K blocks of g samples
% duplicated) or removed (K < 0: that sample dropped), g = round(L/(|K|+1)).
dur = double(tsLast - tsFirst) + 1;                      % ns (TimeRes 1e9)
K = round((dur / L / 1e9 * Fs - 1) * L);
g = round(L / (abs(K) + 1));
D.K = K;  D.g = g;
if K >= 0
    D.raw2open = @(r) r + min(floor((r - 1) / g), K);
    D.open2raw = @(o) open2raw_add(o, g, K);
else
    k = -K;
    D.raw2open = @(r) r - min(floor((r - 1) / g), k);
    D.open2raw = @(o) o + min(floor((o - 1) / (g - 1)), k);
end
end

function r = open2raw_add(o, g, K)
m = floor((o - 1) / (g + 1));
if m < K, r = m * g + min(o - 1 - m * (g + 1), g - 1) + 1; else, r = o - K; end
end

function [ts, ch1, ch15] = read_nsp(f)
fid = fopen(f, 'r', 'ieee-le');
[hdr, nCh, nPk] = nsx_layout(fid);
pk = 13 + 2 * nCh;
fseek(fid, hdr + 1, 'bof');   ts = fread(fid, nPk, 'uint64=>uint64', pk - 8);
fseek(fid, hdr + 13, 'bof');  ch1 = fread(fid, nPk, 'int16=>int16', pk - 2);
fseek(fid, hdr + 13 + 28, 'bof');  ch15 = fread(fid, nPk, 'int16=>int16', pk - 2);
fclose(fid);
end

function [hdr, nCh, nPk] = nsx_layout(fid)
fseek(fid, 0, 'bof');
id = fread(fid, 8, '*char')';  assert(strcmp(id, 'BRSMPGRP'), 'Not an NSx 3.0 file');
fseek(fid, 10, 'bof');  hdr = fread(fid, 1, 'uint32');
fseek(fid, 310, 'bof');  nCh = fread(fid, 1, 'uint32');          % ChannelCount (NSx 3.0 basic header)
fseek(fid, 0, 'eof');  bytes = ftell(fid);
pk = 13 + 2 * nCh;  nPk = (bytes - hdr) / pk;
assert(nPk == round(nPk), 'File is not one-sample-per-packet');
fseek(fid, hdr + 9, 'bof');  np = fread(fid, 1, 'uint32');  assert(np == 1, 'Packets hold %d samples', np);
end

function j = find_packet(fid, hdr, pk, nPk, target)
lo = 1;  hi = nPk;
while lo < hi
    mid = floor((lo + hi) / 2);
    fseek(fid, hdr + (mid - 1) * pk + 1, 'bof');
    t = fread(fid, 1, 'uint64=>uint64');
    if t < target, lo = mid + 1; else, hi = mid; end
end
j = lo;
end
