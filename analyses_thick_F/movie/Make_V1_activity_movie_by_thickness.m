% Make_V1_activity_movie_by_thickness.m — Figaro thick dataset
% Render a V1 activity movie restricted to stimuli from one thickness tier.
%
% Set thicknessSel before running:
%   1 = thin   (lowest third of unique widthPx values, ~72 stimuli)
%   2 = medium (middle third)
%   3 = thick  (highest third)
%   0 = all thicknesses pooled (same as Make_V1_activity_movie.m)
%
% Prerequisites: Line_Stimuli.m         (builds Tall_V1_thick_F.mat)
%                Analyse_Line_Stimuli.m  (builds SNR_capsules_F_thick.mat,
%                                         Resp_capsules_F_thick.mat)

if ~exist('thicknessSel', 'var')
    thicknessSel = 1;
end

SNRthr               = 0.5;   % minimum onset SNR for primary visually driven sites
pTDthr               = 0.05;  % p-value threshold for attention-modulation rescue
NminMatched          = 20;    % minimum matched T/D trial weight for attention rescue
MinObjectStim        = 1;     % site must fall on target/distractor in at least this many stimuli
UseExpandedSelection = true;  % true: onset OR attention sites; false: onset-only
OnlyOnObjects        = false; % true: only target/distractor points; false: include background
MarkerSize           = 5;
ForceRender          = true;

% Canonical example stimulus per tier.
switch thicknessSel
    case 0,  ExampleStimulus = 12;
    case 1,  ExampleStimulus = 1;
    case 2,  ExampleStimulus = 12;
    case 3,  ExampleStimulus = 17;
    otherwise
        error('thicknessSel must be 0 (all), 1 (thin), 2 (medium), or 3 (thick).');
end

cfg          = config_thick_F();
tallFile     = 'Tall_V1_thick_F.mat';
snr3binFile  = 'SNR_capsules_F_thick.mat';
respMovieFile = 'Resp_capsules_F_thick.mat';

if thicknessSel == 0
    tierTag = '';
else
    tierTag = sprintf('_t%d', thicknessSel);
end
outFile = fullfile(cfg.resultsDir, ...
    sprintf('V1_N_activity_movie_stim%03d%s.mp4', ExampleStimulus, tierTag));

if exist(outFile, 'file') == 2 && ~ForceRender
    fprintf('Skipping render (output already exists). Set ForceRender=true to re-render.\n  %s\n', outFile);
    return;
end

tallPath      = fullfile(cfg.matDir, tallFile);
snr3binPath   = fullfile(cfg.matDir, snr3binFile);
respMoviePath = fullfile(cfg.matDir, respMovieFile);

assert(exist(tallPath,      'file') == 2, 'Missing %s. Run Line_Stimuli.m first.', tallPath);
assert(exist(snr3binPath,   'file') == 2, 'Missing %s. Run Analyse_Line_Stimuli.m first.', snr3binPath);
assert(exist(respMoviePath, 'file') == 2, 'Missing %s. Run Analyse_Line_Stimuli.m first.', respMoviePath);

% Load geometry table.
Stall     = load(tallPath);
assert(isfield(Stall, 'Tall_V1') && isstruct(Stall.Tall_V1), ...
    '%s must contain struct Tall_V1.', tallFile);
Tall_V1   = Stall.Tall_V1;
ALLCOORDS = Stall.ALLCOORDS;
ALLTAB    = Stall.ALLTAB;

nStimTotal = numel(Tall_V1);
RFrange    = cfg.chanV1(:);
RFrange    = RFrange(RFrange <= height(Tall_V1(1).T));
siteRows   = RFrange;
nV1        = numel(siteRows);

% ---- Thickness tier selection -----------------------------------------------
allWidths    = ALLTAB(1:nStimTotal, 7);
uniqueWidths = sort(unique(allWidths(allWidths > 0)));
nWidths      = numel(uniqueWidths);
stim_thickness = zeros(nStimTotal, 1);
for wi = 1:nWidths
    stim_thickness(allWidths == uniqueWidths(wi)) = wi;
end

if thicknessSel == 0
    selectedStimIdx = (1:nStimTotal)';
    fprintf('Thickness filter: all pooled (%d stimuli, %d unique widths)\n', ...
        nStimTotal, nWidths);
else
    assert(nWidths >= 3 && mod(nWidths, 3) == 0, ...
        'Expected a number of unique widths divisible by 3, got %d.', nWidths);
    nPerTier    = nWidths / 3;
    tierLow     = (thicknessSel - 1) * nPerTier + 1;
    tierHigh    = thicknessSel * nPerTier;
    tierNames   = {'thin','medium','thick'};
    selectedStimIdx = find(stim_thickness >= tierLow & stim_thickness <= tierHigh);
    assert(~isempty(selectedStimIdx), ...
        'No stimuli found for thicknessSel=%d.', thicknessSel);
    fprintf('Thickness filter: tier %d (%s) — %d / %d stimuli | width ranks %d-%d of %d\n', ...
        thicknessSel, tierNames{thicknessSel}, numel(selectedStimIdx), nStimTotal, ...
        tierLow, tierHigh, nWidths);
end

% ---- Site screening ---------------------------------------------------------
nTargetStim = zeros(nV1, 1);
nDistrStim  = zeros(nV1, 1);
for stim = selectedStimIdx(:)'
    T      = Tall_V1(stim).T;
    assign = string(T.assignment(siteRows));
    nTargetStim = nTargetStim + (assign == "target");
    nDistrStim  = nDistrStim  + (assign == "distractor");
end
nObjectStim = nTargetStim + nDistrStim;
hasObjectRF = nObjectStim >= MinObjectStim;

S_r3    = load(snr3binPath, 'R');
R3_full = S_r3.R;
R3      = R3_full;
R3.meanAct   = R3_full.meanAct(siteRows, :, :);
R3.meanSqAct = R3_full.meanSqAct(siteRows, :, :);
if ismatrix(R3_full.nTrials) && size(R3_full.nTrials,1) >= max(siteRows)
    R3.nTrials = R3_full.nTrials(siteRows, :);
else
    R3.nTrials = R3_full.nTrials;
end

% SNR and attention screening use the full stimulus set so that Tall_V1 and
% R3 dimensions remain consistent (compute_snr_per_color_sites requires them
% to match). Thickness filtering is applied only to the movie rendering via
% StimIdx, which averages responses only from the selected tier.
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

fprintf('Rendering V1 activity movie — Figaro thick, tier %d\n', thicknessSel);
fprintf('  Example stimulus : %d\n', ExampleStimulus);
fprintf('  Stim subset      : %d / %d stimuli\n', numel(selectedStimIdx), nStimTotal);
fprintf('  Site selection   : %s (%d sites)\n', selectionLabel, numel(siteIdx));
fprintf('  OnlyOnObjects    : %d\n', OnlyOnObjects);
fprintf('  Output           : %s\n', outFile);

% ---- High-resolution response struct for movie frames -----------------------
S_resp      = load(respMoviePath, 'R');
R_resp_full = S_resp.R;
R_resp      = R_resp_full;
R_resp.meanAct   = R_resp_full.meanAct(siteRows, :, :);
R_resp.meanSqAct = R_resp_full.meanSqAct(siteRows, :, :);
if ismatrix(R_resp_full.nTrials) && size(R_resp_full.nTrials,1) >= max(siteRows)
    R_resp.nTrials = R_resp_full.nTrials(siteRows, :);
else
    R_resp.nTrials = R_resp_full.nTrials;
end

make_activity_movie_wrapper_safe(outFile, ...
    Tall_V1, ALLCOORDS, ALLTAB, ExampleStimulus, R_resp, SNR, ...
    'UseOnlyV1',      false, ...
    'OnlyOnObjects',  OnlyOnObjects, ...
    'SiteIdx',        siteIdx, ...
    'StimIdx',        selectedStimIdx(:)', ...
    'MarkerSize',     MarkerSize, ...
    'ProjectionMode', 'raw_pixels');

