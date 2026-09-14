% Line_Stimuli_thick.m
% Data loading for the thick-quartile dataset (Nilson).
%
% Loads the three data sources needed for the thick pipeline:
%   ALLCOORDS  - stimulus arm geometry (from thick2 session log)
%   ALLMAT     - per-trial table (2146 trials x 11 cols), integrated across sessions
%   normMUA    - normalised neural responses (1024 chans x 2146 trials x 700 time)
%
% ALLMAT column layout:
%   1  stimNum       (stimulus index, 1–216)
%   2  array#        (target array for this trial)
%   3  cones         (distance from cue in RFs)
%   4  attention     (2 = attention ON the RF)
%   5  direction     (ignore)
%   6  angle         (ignore)
%   7  widthPx       (line width in pixels — confirmed identical to ALLTAB col 7)
%   8  color         (green vs purple, 1 or 2 — identical to ALLTAB col 8)
%   9  correct       (1 = correct trial)
%  10  unknown/unused for Nilson
%  11  session       (1 = first day, etc.)

% Get file directories
cfg    = config_thick();
LogDir = cfg.logsDir;

% load ALLCOORDS to recreate stimuli
load(fullfile(LogDir, cfg.tabFile), 'ALLCOORDS');  % loads ALLCOORDS from first recording - gives per
% stimulus the stimulus properties to recreate image (similar for each
% recording session)

% load normMUA and trial info
m1 = matfile(fullfile(cfg.monkeyDir, cfg.normMUAFile));
m2 = matfile(fullfile(cfg.monkeyDir, cfg.trialsFile));

SNR    = m1.SNR;
[NChansGlob, NTrialsGlob, NTimesGlob] = size(m1, 'normMUA');
ALLMAT = m2.ALLMAT;
tb     = m2.tb;

% RF setup
RFs
RF_units = {1:512; 513:768; 769:1024};
for region = 1:3
    RFrange = RF_units{region};
    x_rf = x(RFrange);
    y_rf = y(RFrange);

    % Build ALLTAB from ALLMAT
    % ALLMAT col 1 = stimulus number (1–216), col 7 = widthPx, col 8 = colIdx.
    % widthPx and colIdx are fixed properties of each stimulus, so every trial
    % for the same stimNum has the same values — we take the first occurrence.
    [~, firstOcc] = unique(ALLMAT(:, 1));
    nStim  = max(ALLMAT(:, 1));
    ALLTAB = zeros(nStim, 8);
    ALLTAB(ALLMAT(firstOcc, 1), 7) = ALLMAT(firstOcc, 7);
    ALLTAB(ALLMAT(firstOcc, 1), 8) = ALLMAT(firstOcc, 8);

    % Classify RFs on sample stimulus
    stimNum = 139;
    T = rf_table_target_distractor(ALLCOORDS, ALLTAB, stimNum, x_rf, y_rf);
    T.assignment(isnan(T.x_px) | isnan(T.y_px)) = "NaN";

    % Filter by assignment
    sites_bg  = T.RF(T.assignment == "background");   % off-object RFs
    sites_tgt = T.RF(T.assignment == "target");        % on target arm
    sites_dst = T.RF(T.assignment == "distractor");    % on distractor arm

    % Plot RFs on sample stimulus
    % plot_stim_with_RFs(ALLCOORDS, ALLTAB, stimNum, x_rf(sites_bg), y_rf(sites_bg)); % only plot bg
    % plot_stim_with_RFs(ALLCOORDS, ALLTAB, stimNum, x_rf(sites_tgt), y_rf(sites_tgt)); % only plot target
    % plot_stim_with_RFs(ALLCOORDS, ALLTAB, stimNum, x_rf(sites_dst), y_rf(sites_dst)); % only plot distr
    plot_stim_with_RFs(ALLCOORDS, ALLTAB, stimNum, x_rf, y_rf); % plot all
end