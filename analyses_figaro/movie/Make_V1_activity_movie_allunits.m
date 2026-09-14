% Make_V1_activity_movie_allunits.m
% Renders a V1 activity movie that shows ALL recorded units – target-arm,
% distractor-arm, AND background-assigned sites – with no SNR filtering.
%
% Uses the same normalisation (muTop - muSpont) as Make_V1_activity_movie.m
% but passes every V1 site to make_activity_movie_allunits so that neurons
% outside the GC arms also appear at their projected arc positions.

Monkey = 2;              % 1 = Nilson, 2 = Figaro
ExampleStimulus = 38;   % canonical projection frame
MarkerSize = 5;
ForceRender = false;

cfg = config_figaro();

if Monkey == 2
    monkeySuffix  = "F";
    tabFile       = "ObjAtt_lines_monkeyF_20240402_B1";
    tallFile      = 'Tall_V1_lines_F.mat';
    resp3binFile  = 'SNR_capsules_F_d12.mat';
    respMovieFile = 'Resp_capsules_F_d12.mat';
elseif Monkey == 1
    error('Make_V1_activity_movie_allunits:NilsonNotConfigured', ...
        'Set tabFile and tallFile for Nilson before running.');
else
    error('Make_V1_activity_movie_allunits:InvalidMonkey', 'Monkey must be 1 or 2.');
end

outFile = fullfile(cfg.figDirV1, ...
    sprintf('V1_activity_movie_allunits_%s_stim%03d.mp4', char(monkeySuffix), ExampleStimulus));

if exist(outFile,'file') == 2 && ~ForceRender
    fprintf('Skipping – output already exists:\n%s\nSet ForceRender = true to re-render.\n', outFile);
    return;
end

% Load V1 geometry.
% Tall_V1_lines_F.mat does not embed ALLCOORDS / ALLTAB, so load them
% from the log directory (same as Analyse_Line_Stimuli.m and Make_V1_activity_movie.m).
Stall     = load(fullfile(cfg.matDir, tallFile));
assert(isfield(Stall,'Tall_V1'), '%s must contain Tall_V1.', tallFile);
Tall_V1   = Stall.Tall_V1;

Sgeo      = load(fullfile(cfg.logsDir, char(tabFile)));
assert(isfield(Sgeo,'ALLCOORDS'), 'Tab file must contain ALLCOORDS.');
ALLCOORDS = Sgeo.ALLCOORDS;

Srtab     = load(fullfile(cfg.logsDir, 'RANDTAB_lines_monkeyF_BMP.mat'));
assert(isfield(Srtab,'ALLTAB'), 'RANDTAB_lines_monkeyF_BMP.mat must contain ALLTAB.');
ALLTAB    = Srtab.ALLTAB;

RFrange   = (1:512).';      % all V1 channels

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
SNR = compute_snr_per_color_sites(R3, Tall_V1, RFrange, 'Verbose', false);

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

fprintf('V1 allunits movie: %d sites, example stim %d\nOutput: %s\n', ...
    numel(RFrange), ExampleStimulus, outFile);

make_activity_movie_allunits(outFile, Tall_V1, ALLCOORDS, ALLTAB, ExampleStimulus, ...
    R_resp, SNR, 'MarkerSize', MarkerSize);
