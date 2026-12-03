% Make_V1_activity_movie.m — Figaro thick dataset
% Render a visually driven V1 activity movie for the thick line-task stimulus set.
if exist('thicknessSel', 'var')
    switch thicknessSel % stim 17 = thick-tier example; 12 = pooled/medium; 1 = thin
        case 0
            ExampleStimulus = 12;
        case 1
            ExampleStimulus = 1;
        case 2
            ExampleStimulus = 12;
        case 3
            ExampleStimulus = 17;
    end
else
    ExampleStimulus = 12;
end
SNRthr               = 0.5;   % minimum onset SNR for primary visually driven sites
pTDthr               = 0.05;%0.05;  % p-value threshold for attention-modulation rescue
NminMatched          = 20;%20;    % minimum matched T/D trial weight for attention rescue
MinObjectStim        = 1;     % site must fall on target/distractor in at least this many stimuli
UseExpandedSelection = true;  % true: onset OR attention sites; false: onset-only
OnlyOnObjects        = false; % true: only target/distractor points; false: include background
MarkerSize           = 5;
ForceRender          = true;

cfg = config_thick_F();

monkeySuffix = "F";
tallFile      = 'Tall_V1_thick_F.mat';
snr3binFile   = 'SNR_capsules_F_thick.mat';
respMovieFile = 'Resp_capsules_F_thick.mat';

outFile = fullfile(cfg.resultsDir, ...
    sprintf('V1_N_activity_movie_stim%03d.mp4', ExampleStimulus));

if exist(outFile, 'file') == 2 && ~ForceRender
    fprintf('Skipping render (output already exists). Set ForceRender=true to re-render.\n  %s\n', outFile);
    return;
end

tallPath      = fullfile(cfg.matDir, tallFile);
snr3binPath   = fullfile(cfg.matDir, snr3binFile);
respMoviePath = fullfile(cfg.matDir, respMovieFile);

assert(exist(tallPath,      'file') == 2, 'Missing %s. Run Line_Stimuli.m first.', tallPath);
assert(exist(snr3binPath,   'file') == 2, 'Missing %s.', snr3binPath);
assert(exist(respMoviePath, 'file') == 2, 'Missing %s.', respMoviePath);

% Load V1 geometry table — ALLCOORDS and ALLTAB are embedded in this file.
Stall     = load(tallPath);
Tall_V1   = Stall.Tall_V1;
ALLCOORDS = Stall.ALLCOORDS;
ALLTAB    = Stall.ALLTAB;

RFrange  = cfg.chanV1(:);
RFrange  = RFrange(RFrange <= height(Tall_V1(1).T));
nV1      = numel(RFrange);
siteRows = RFrange;

% Count how many stimuli each site has a target/distractor RF assignment for.
nTargetStim = zeros(nV1, 1);
nDistrStim  = zeros(nV1, 1);
for stim = 1:numel(Tall_V1)
    T      = Tall_V1(stim).T;
    assign = string(T.assignment(siteRows));
    nTargetStim = nTargetStim + (assign == "target");
    nDistrStim  = nDistrStim  + (assign == "distractor");
end
nObjectStim = nTargetStim + nDistrStim;
hasObjectRF = nObjectStim >= MinObjectStim;

% 3-bin responses for site screening and SNR computation.
R3tmp = load(snr3binPath);
R3 = R3tmp.R;
R3.meanAct   = R3tmp.R.meanAct(siteRows, :, :);
R3.meanSqAct = R3tmp.R.meanSqAct(siteRows, :, :);
if ismatrix(R3tmp.R.nTrials) && size(R3tmp.R.nTrials, 1) >= max(siteRows)
    R3.nTrials = R3tmp.R.nTrials(siteRows, :);
else
    R3.nTrials = R3tmp.R.nTrials;
end

SNR    = compute_snr_per_color_sites(R3, Tall_V1, siteRows, 'Verbose', false);
SNRmat = [SNR.yellowEarly(siteRows), SNR.yellowLate(siteRows), ...
    SNR.purpleEarly(siteRows), SNR.purpleLate(siteRows)];
[bestSNR, ~] = max(SNRmat, [], 2, 'omitnan');

optsTD = struct('timeIdx', 3, 'excludeOverlap', true, 'verbose', false);
OUTtd  = attention_modulation_V1_3bin(R3, Tall_V1, SNR, optsTD);

matchedN       = OUTtd.wY + OUTtd.wP;
isOnsetDriven  = hasObjectRF & isfinite(bestSNR) & (bestSNR > SNRthr);
isAttentionMod = hasObjectRF & isfinite(OUTtd.pValueTD) & ...
    (OUTtd.pValueTD < pTDthr) & (matchedN >= NminMatched);

if UseExpandedSelection
    siteIdx        = find(isOnsetDriven | isAttentionMod);
    selectionLabel = 'onset OR attention';
else
    siteIdx        = find(isOnsetDriven);
    selectionLabel = 'onset only';
end

assert(~isempty(siteIdx), ...
    'No V1 sites passed the requested selection (%s).', selectionLabel);

fprintf('Rendering V1 activity movie — Figaro thick\n');
fprintf('  Example stimulus : %d\n', ExampleStimulus);
fprintf('  Site selection   : %s (%d sites)\n', selectionLabel, numel(siteIdx));
fprintf('  OnlyOnObjects    : %d\n', OnlyOnObjects);
fprintf('  Output           : %s\n', outFile);

% High-resolution response struct for movie frames.
Rtmp   = load(respMoviePath);
R_resp = Rtmp.R;
R_resp.meanAct   = Rtmp.R.meanAct(siteRows, :, :);
R_resp.meanSqAct = Rtmp.R.meanSqAct(siteRows, :, :);
if ismatrix(Rtmp.R.nTrials) && size(Rtmp.R.nTrials, 1) >= max(siteRows)
    R_resp.nTrials = Rtmp.R.nTrials(siteRows, :);
else
    R_resp.nTrials = Rtmp.R.nTrials;
end

if exist('thicknessSel', 'var')
    % Thickness filter
    allWidths_tmp    = ALLTAB(1:numel(Tall_V1), 7);
    uniqueWidths_tmp = sort(unique(allWidths_tmp(allWidths_tmp > 0)));
    nWidths_tmp      = numel(uniqueWidths_tmp);
    stim_thickness   = zeros(numel(Tall_V1), 1);
    for si_tmp = 1:nWidths_tmp
        stim_thickness(allWidths_tmp == uniqueWidths_tmp(si_tmp)) = si_tmp;
    end

    if thicknessSel == 0
        selectedStimIdx = (1:numel(Tall_V1))';
        thicknessTag    = '';
        fprintf('Thickness filter: all pooled (%d stimuli, %d unique widths: %s px)\n', ...
            numel(Tall_V1), nWidths_tmp, mat2str(uniqueWidths_tmp));
    else
        assert(thicknessSel >= 1 && thicknessSel <= 3, ...
            'thicknessSel=%d must be 0 (all), 1 (thin), 2 (medium), or 3 (thick).', thicknessSel);
        assert(nWidths_tmp >= 3 && mod(nWidths_tmp, 3) == 0, ...
            'Expected a number of unique widths divisible by 3, got %d.', nWidths_tmp);
        nPerTier_tmp  = nWidths_tmp / 3;
        tierLow_tmp   = (thicknessSel - 1) * nPerTier_tmp + 1;
        tierHigh_tmp  = thicknessSel * nPerTier_tmp;
        tierNames_tmp = {'thin','medium','thick'};
        selectedStimIdx = find(stim_thickness >= tierLow_tmp & stim_thickness <= tierHigh_tmp);
        assert(~isempty(selectedStimIdx), 'No stimuli found for thicknessSel=%d.', thicknessSel);
        thicknessTag = sprintf('_t%d', thicknessSel);
        fprintf('Thickness filter: tier %d (%s) — %d / %d stimuli | width ranks %d-%d of %d\n', ...
            thicknessSel, tierNames_tmp{thicknessSel}, numel(selectedStimIdx), numel(Tall_V1), ...
            tierLow_tmp, tierHigh_tmp, nWidths_tmp);
    end

else
    selectedStimIdx = 1:numel(Tall_V1,1);
end

make_activity_movie_wrapper_safe(outFile, ...
    Tall_V1, ALLCOORDS, ALLTAB, ExampleStimulus, R_resp, SNR, ...
    'UseOnlyV1', false, ...
    'OnlyOnObjects', OnlyOnObjects, ...
    'SiteIdx', siteIdx, ...
    'MarkerSize', MarkerSize, ...
    'StimIdx', selectedStimIdx, ...
    'ProjectionMode', 'raw_pixels');
