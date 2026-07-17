% LogDir is defined in Line_Stimuli (= cfg.logsDir from config_figaro)

% RANDTAB sessions from the 3 neural recording days (April 2024 only).
% Feb/Mar sessions used a different stimulus set (4 widths: 30.78/45.90/51.58/58.66)
% and do not match the neural data (which has widths 30.78/39.28/45.90).
RandFiles = {
    "RANDTAB_ObjAtt_lines_monkeyF_20240402_B1"
    "RANDTAB_ObjAtt_lines_monkeyF_20240402_B2"
    "RANDTAB_ObjAtt_lines_monkeyF_20240402_B3"
    "RANDTAB_ObjAtt_lines_monkeyF_20240403_B1"
    "RANDTAB_ObjAtt_lines_monkeyF_20240403_B2"
    "RANDTAB_ObjAtt_lines_monkeyF_20240404_B1"
    "RANDTAB_ObjAtt_lines_monkeyF_20240404_B2"
    "RANDTAB_ObjAtt_lines_monkeyF_20240404_B3"
    "RANDTAB_ObjAtt_lines_monkeyF_20240404_B4"
    "RANDTAB_ObjAtt_lines_monkeyF_20240405_B1"
    "RANDTAB_ObjAtt_lines_monkeyF_20240405_B2"
};

% combine all RANDTABS in one, because single ones do not have all stimuli.
S = load(fullfile(LogDir, RandFiles{1}));  RTAB = S.RANDTAB;
for k = 2:numel(RandFiles)
    S = load(fullfile(LogDir, RandFiles{k}));
    RTAB = [RTAB; S.RANDTAB]; %#ok<AGROW>
end

% Determine the valid stimulus range from ALLCOORDS: only stim_1..stim_N
% fields exist; RANDTAB may cover extra IDs from sessions with a larger set.
TabFile = "ObjAtt_lines_monkeyF_20240402_B1";
Scoords = load(fullfile(LogDir, TabFile), 'ALLCOORDS');
allFields = fieldnames(Scoords.ALLCOORDS);
stimFields = allFields(startsWith(allFields, 'stim_'));
nStim = max(cellfun(@(f) str2double(f(6:end)), stimFields));
RTAB = RTAB(RTAB(:,1) <= nStim, :);   % drop IDs beyond what ALLCOORDS covers

RTAB384 = nan(nStim, 8);   % output (216 rows for Figaro)
badStim  = [];              % stimuli with mismatches
badCount = [];              % how many rows differ from the first

for s = 1:nStim
    idx = (RTAB(:,1) == s);
    if ~any(idx)
        % stimulus not present in RTAB; leave as NaNs (or error if you prefer)
        continue
    end

    rows = RTAB(idx, :);
    base = rows(1, :);
    RTAB384(s, :) = base;

    % check all rows match the first row
    mismatch = any(rows ~= base, 2);   % row-wise mismatch
    if any(mismatch)
        badStim(end+1)  = s; %#ok<AGROW>
        badCount(end+1) = sum(mismatch);
    end
end

% Report
if isempty(badStim)
    fprintf('All repeats are identical for all stimuli found.\n');
else
    fprintf('Mismatches found in %d stimuli:\n', numel(badStim));
    disp(table(badStim(:), badCount(:), 'VariableNames', {'stim','nMismatchingRows'}));
end

outName = sprintf('RTAB%d.mat', nStim);
save(fullfile(LogDir, outName), 'RTAB384');
