%% extract_sacc_times_N.m
% Saccade-onset times for every trial in the Nilson lines and thick2
% ALLMAT, read from the Blackrock digital events (instance1 .nev).
%
% Digital word (verified on 20220215 B1, see README.md):
%   1 = error, 2 = stim on, 8 = reward, 16 = eye left fixation window
%   (saccade bit), 32 = trial end, 128 = correct.
% Saccade time = first rising edge of bit 4 (value 16) after the stim bit,
% in ms re stim bit. Go cue (endpoint dots + green fix point) is at
% TARGT = 500 ms re stim, so RT re go ~ sacc_ms - 500.
% NOTE: MUA t = 0 is the photodiode onset, a few ms after the stim bit
% (dio_onset, not read here); the offset is shared by all trials.
%
% Matching: extract_MUA keeps MAT rows with MAT(:,end)~=0 in block order;
% collect_MUA concatenates day -> block (blocks with acc < .75 dropped).
% ALLMAT col10 = block, col11 = day. Each block is checked on stim ID
% (col1) and outcome (col9) before the times are accepted.
%
% Output: results_thick/saccade_rt/sacc_times_N.mat  (struct S.lines, S.thick2)

clear; clc;
addpath(genpath('//vs03/vs03-vandc-2/Object_attention/Shapes/_code/code_utils/NPMK'));

rawRoot = '\\vs03\vs03-vandc-2\Object_attention\Shapes\monkeyN\';
logRoot = [rawRoot '_logs\'];
here    = fileparts(mfilename('fullpath'));
capsRoot = fullfile(here, '..', '..', '..', '..');
outDir  = fullfile(capsRoot, 'results_thick', 'saccade_rt');
if ~exist(outDir, 'dir'), mkdir(outDir); end
tmpDir  = fullfile(tempdir, 'sacc_nev');
if ~exist(tmpDir, 'dir'), mkdir(tmpDir); end

DS = struct( ...
    'name',   {'lines', 'thick2'}, ...
    'mua',    {fullfile(capsRoot,'data','Mr Nilson','ObjAtt_lines_MUA_trials.mat'), ...
               fullfile(capsRoot,'data','Mr Nilson','ObjAtt_lines_MUA_trials_thick2.mat')}, ...
    'dates',  {{'20220131','20220201','20220204'}, {'20220215','20220216','20220217'}}, ...
    'logfmt', {'ObjAtt_lines_monkeyN_%s_B%d.mat', 'ObjAtt_lines_monkeyN_thick2_%s_B%d.mat'});

BIT_STIM = 2; BIT_SACC = 16; BIT_ERR = 1; BIT_COR = 128;

S = struct();
for iD = 1:numel(DS)
    d = DS(iD);
    A = load(d.mua, 'ALLMAT'); ALLMAT = A.ALLMAT;
    nT = size(ALLMAT, 1);
    sacc_ms  = nan(nT, 1);     % saccade bit re stim bit
    trialEnd = nan(nT, 1);     % trial-end bit re stim bit
    nSaccBits = nan(nT, 1);    % # saccade-bit edges between stim and outcome
    blk = unique(ALLMAT(:, [11 10]), 'rows');
    fprintf('\n=== %s: %d trials, %d blocks\n', d.name, nT, size(blk,1));

    for iB = 1:size(blk, 1)
        day = blk(iB,1); b = blk(iB,2); dt = d.dates{day};
        rows = find(ALLMAT(:,11) == day & ALLMAT(:,10) == b);

        L = load([logRoot sprintf(d.logfmt, dt, b)], 'MAT'); MAT = L.MAT;

        nevSrc = sprintf('%s%s\\Block_%d\\instance1_B%03d.nev', rawRoot, dt, b, b);
        nevLoc = fullfile(tmpDir, sprintf('%s_B%d.nev', dt, b));
        if ~isfile(nevLoc), copyfile(nevSrc, nevLoc); end
        E = openNEV(nevLoc, 'nosave', 'noread');
        v = double(E.Data.SerialDigitalIO.UnparsedData(:));
        t = double(E.Data.SerialDigitalIO.TimeStamp(:)) / 30;   % ms

        rise = @(m) find(bitand(v, m) > 0 & [true; bitand(v(1:end-1), m) == 0]);
        iStim = rise(BIT_STIM); iSacc = rise(BIT_SACC); iEnd = rise(32);
        assert(numel(iStim) == size(MAT,1), '%s B%d: %d stim bits vs %d MAT rows', ...
            dt, b, numel(iStim), size(MAT,1));

        tStim = t(iStim); tNext = [tStim(2:end); inf];
        blkSacc = nan(numel(iStim),1); blkEnd = nan(numel(iStim),1); blkN = zeros(numel(iStim),1);
        for k = 1:numel(iStim)
            in = t(iSacc) > tStim(k) & t(iSacc) < tNext(k);
            ts = t(iSacc(in)) - tStim(k);
            te = t(iEnd(t(iEnd) > tStim(k) & t(iEnd) < tNext(k))) - tStim(k);
            if ~isempty(ts), blkSacc(k) = ts(1); end
            if ~isempty(te), blkEnd(k) = te(1); ts = ts(ts < te(1)); end
            blkN(k) = numel(ts);
        end

        keep = MAT(:,end) ~= 0;
        assert(sum(keep) == numel(rows), '%s B%d: %d kept vs %d ALLMAT rows', dt, b, sum(keep), numel(rows));
        assert(isequal(MAT(keep,1), ALLMAT(rows,1)), '%s B%d: stim IDs differ', dt, b);
        assert(isequal(MAT(keep,end), ALLMAT(rows,9)), '%s B%d: outcomes differ', dt, b);

        sacc_ms(rows) = blkSacc(keep);
        trialEnd(rows) = blkEnd(keep);
        nSaccBits(rows) = blkN(keep);
        fprintf('%s B%d: %3d trials, sacc median %.0f ms (range %.0f-%.0f), missing %d\n', ...
            dt, b, numel(rows), median(blkSacc(keep),'omitnan'), min(blkSacc(keep)), ...
            max(blkSacc(keep)), sum(isnan(blkSacc(keep))));
    end

    S.(d.name) = struct('sacc_ms', sacc_ms, 'rt_go_ms', sacc_ms - 500, ...
        'trialEnd_ms', trialEnd, 'nSaccBits', nSaccBits, ...
        'correct', ALLMAT(:,9), 'day', ALLMAT(:,11), 'block', ALLMAT(:,10), ...
        'stim', ALLMAT(:,1));
end

save(fullfile(outDir, 'sacc_times_N.mat'), 'S');
fprintf('\nSaved %s\n', fullfile(outDir, 'sacc_times_N.mat'));
