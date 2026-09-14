% Make_V4_activity_movie_allunits.m
% Renders a V4 activity movie that shows ALL recorded V4 units – target-arm,
% distractor-arm, AND background-assigned sites – with no SNR filtering.

Monkey = 2;              % 1 = Nilson, 2 = Figaro
ExampleStimulus = 38;
MarkerSize = 5;
ForceRender = false;

cfg = config_figaro();

if Monkey == 2
    monkeySuffix  = "F";
    tallFile      = 'Tall_V4_lines_F.mat';
    resp3binFile  = 'SNR_capsules_F_d12.mat';
    respMovieFile = 'Resp_capsules_F_d12.mat';
elseif Monkey == 1
    monkeySuffix  = "N";
    tallFile      = 'Tall_V4_lines_N.mat';
    resp3binFile  = 'SNR_capsules_N_d12.mat';
    respMovieFile = 'Resp_capsules_N_d12.mat';
else
    error('Make_V4_activity_movie_allunits:InvalidMonkey', 'Monkey must be 1 or 2.');
end

outFile = fullfile(cfg.figDirV4, ...
    sprintf('V4_activity_movie_allunits_%s_stim%03d.mp4', char(monkeySuffix), ExampleStimulus));

if exist(outFile,'file') == 2 && ~ForceRender
    fprintf('Skipping – output already exists:\n%s\nSet ForceRender = true to re-render.\n', outFile);
    return;
end

% Load V4 geometry (ALLCOORDS and ALLTAB are embedded in the Tall file).
Sgeo = load(fullfile(cfg.matDir, tallFile));
assert(isfield(Sgeo,'Tall_V4') && isfield(Sgeo,'ALLCOORDS') && ...
    isfield(Sgeo,'ALLTAB') && isfield(Sgeo,'RFrange'), ...
    '%s must contain Tall_V4, ALLCOORDS, ALLTAB, and RFrange.', tallFile);

Tall_V4   = Sgeo.Tall_V4;
ALLCOORDS = Sgeo.ALLCOORDS;
ALLTAB   = Sgeo.ALLTAB;
RFrange   = Sgeo.RFrange(:);
nV4       = numel(RFrange);
siteRows  = (1:nV4).';

% 3-bin struct for normalisation only.
R3_full = load_capsules_struct_exclusion_aware( ...
    fullfile(cfg.matDir, resp3binFile), monkeySuffix, 'cfg', cfg);
R3 = R3_full;
R3.meanAct   = R3_full.meanAct(RFrange,:,:);
R3.meanSqAct = R3_full.meanSqAct(RFrange,:,:);
if ismatrix(R3_full.nTrials) && size(R3_full.nTrials,1) >= max(RFrange)
    R3.nTrials = R3_full.nTrials(RFrange,:);
else
    R3.nTrials = R3_full.nTrials;
end
SNR = compute_snr_per_color_sites(R3, Tall_V4, siteRows, 'Verbose', false);

% 70-bin movie response struct.
R_full = load_capsules_struct_exclusion_aware( ...
    fullfile(cfg.matDir, respMovieFile), monkeySuffix, 'cfg', cfg);
R_resp = R_full;
R_resp.meanAct   = R_full.meanAct(RFrange,:,:);
R_resp.meanSqAct = R_full.meanSqAct(RFrange,:,:);
if ismatrix(R_full.nTrials) && size(R_full.nTrials,1) >= max(RFrange)
    R_resp.nTrials = R_full.nTrials(RFrange,:);
else
    R_resp.nTrials = R_full.nTrials;
end

fprintf('V4 allunits movie: %d sites, example stim %d\nOutput: %s\n', ...
    nV4, ExampleStimulus, outFile);

make_activity_movie_allunits(outFile, Tall_V4, ALLCOORDS, ALLTAB, ExampleStimulus, ...
    R_resp, SNR, 'MarkerSize', MarkerSize);
