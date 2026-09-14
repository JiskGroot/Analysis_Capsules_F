% Make_IT_activity_movie_allunits.m
% Renders an IT activity movie that shows ALL recorded IT units – target-arm,
% distractor-arm, AND background-assigned sites – with no SNR filtering.

Monkey = 2;              % 1 = Nilson, 2 = Figaro
ExampleStimulus = 38;
MarkerSize = 5;
ForceRender = false;

cfg = config_figaro();

if Monkey == 2
    monkeySuffix  = "F";
    tallFile      = 'Tall_IT_lines_F.mat';
    resp3binFile  = 'SNR_capsules_F_d12.mat';
    respMovieFile = 'Resp_capsules_F_d12.mat';
elseif Monkey == 1
    monkeySuffix  = "N";
    tallFile      = 'Tall_IT_lines_N.mat';
    resp3binFile  = 'SNR_capsules_N_d12.mat';
    respMovieFile = 'Resp_capsules_N_d12.mat';
else
    error('Make_IT_activity_movie_allunits:InvalidMonkey', 'Monkey must be 1 or 2.');
end

outFile = fullfile(cfg.figDirIT, ...
    sprintf('IT_activity_movie_allunits_%s_stim%03d.mp4', char(monkeySuffix), ExampleStimulus));

if exist(outFile,'file') == 2 && ~ForceRender
    fprintf('Skipping – output already exists:\n%s\nSet ForceRender = true to re-render.\n', outFile);
    return;
end

% Load IT geometry (ALLCOORDS and ALLTAB are embedded in the Tall file).
Sgeo = load(fullfile(cfg.matDir, tallFile));
assert(isfield(Sgeo,'Tall_IT') && isfield(Sgeo,'ALLCOORDS') && ...
    isfield(Sgeo,'ALLTAB') && isfield(Sgeo,'RFrange'), ...
    '%s must contain Tall_IT, ALLCOORDS, ALLTAB, and RFrange.', tallFile);

Tall_IT   = Sgeo.Tall_IT;
ALLCOORDS = Sgeo.ALLCOORDS;
ALLTAB   = Sgeo.ALLTAB;
RFrange   = Sgeo.RFrange(:);
nIT       = numel(RFrange);
siteRows  = (1:nIT).';

% Sort Tall_IT by stimNum (as in Make_IT_activity_movie.m).
stimNums = arrayfun(@(x) x.stimNum, Tall_IT(:));
[~, ord] = sort(stimNums(:));
Tall_IT  = Tall_IT(ord);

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
SNR = compute_snr_per_color_sites(R3, Tall_IT, siteRows, 'Verbose', false);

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

fprintf('IT allunits movie: %d sites, example stim %d\nOutput: %s\n', ...
    nIT, ExampleStimulus, outFile);

make_activity_movie_allunits(outFile, Tall_IT, ALLCOORDS, ALLTAB, ExampleStimulus, ...
    R_resp, SNR, 'MarkerSize', MarkerSize);
