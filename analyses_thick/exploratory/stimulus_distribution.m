% stimulus_distribution.m
% Thickness-stratified stimulus analysis for the thick2 dataset (Nilson).
% Self-contained: loads everything from config_thick() paths.

%% ── Run switches ─────────────────────────────────────────────────────────
RUN_PREPROCESSING        = true;
RUN_BUILD_TALL           = true;
RUN_SNR_NORM             = true;
RUN_ACTIVITY_MOVIE       = true;
RUN_ACTIVITY_TIMECOURSE  = true;
RUN_ATTENTION_STATIC     = true;
RUN_ATTENTION_TIMECOURSE = true;
RUN_ATTENTION_MOVIE      = true;

%% ── Parameters ───────────────────────────────────────────────────────────
P = struct();
P.snrThr      = 0.70;
P.areaNames   = {'V1','V4','IT'};
P.areaRanges  = {1:512, 513:768, 769:1024};
P.groupNames  = {'pooled','thin','medium','thick'};
P.groupColors = {[0 0 0], [0.2 0.5 0.9], [0.5 0.8 0.3], [0.9 0.3 0.2]};
P.exampleStim = 1;           % stimulus used for image background in movies
P.attWin3     = [-150 0; 50 150; 300 500];  % spont / early / late (ms)
P.smoothW     = 3;           % moving-average bins for time-course display
P.nBinsHires  = 70;          % time bins for high-res response / movies

%% ── Setup: load data ─────────────────────────────────────────────────────
cfg    = config_thick();
LogDir = cfg.logsDir;
saveFig = @(fpath) exportgraphics(gcf, [fpath '.png'], 'Resolution', 150);

Sgeo      = load(fullfile(LogDir, cfg.tabFile));
ALLCOORDS = Sgeo.ALLCOORDS;

m1 = matfile(fullfile(cfg.monkeyDir, cfg.normMUAFile));
m2 = matfile(fullfile(cfg.monkeyDir, cfg.trialsFile));

ALLMAT = m2.ALLMAT;
tb     = double(m2.tb);  tb = tb(:)';

% Build ALLTAB (cols 7 and 8 from ALLMAT, identical to Line_Stimuli_thick)
[~, firstOcc] = unique(ALLMAT(:,1));
nStim  = max(ALLMAT(:,1));            % 216
ALLTAB = zeros(nStim, 8);
ALLTAB(ALLMAT(firstOcc,1), 7) = ALLMAT(firstOcc, 7);
ALLTAB(ALLMAT(firstOcc,1), 8) = ALLMAT(firstOcc, 8);

% RF coordinates for all 1024 channels from THINGS dataset
% config_thick overrides matDir to data_mat_thick; the RF file lives in the base data_mat.
rfCandidates = { fullfile(cfg.matDir, 'THINGS_RF1s_N.mat'), ...
    fullfile(cfg.matRoot, 'data', 'data_mat', 'THINGS_RF1s_N.mat'), ...
    fullfile(cfg.dataRoot, 'Mr Nilson', 'THINGS_RF1s_N.mat') };
rfFile = '';
for k = 1:numel(rfCandidates)
    if exist(rfCandidates{k}, 'file') == 2, rfFile = rfCandidates{k}; break; end
end
assert(~isempty(rfFile), 'Cannot find THINGS_RF1s_N.mat — checked:\n  %s', ...
    strjoin(rfCandidates, '\n  '));
rfData   = load(rfFile, 'all_centrex', 'all_centrey', 'all_szx', 'all_szy');
x_rf_all = rfData.all_centrex(:);   % [1024 x 1]
y_rf_all = rfData.all_centrey(:);
all_szx  = abs(rfData.all_szx(:));  % RF size is always positive
all_szy  = abs(rfData.all_szy(:));

% Cone level per stimulus (constant within a stimulus; use max-accumulate)
conePerStim = accumarray(ALLMAT(:,1), ALLMAT(:,3), [nStim,1], @max, 0);
coneLevels  = unique(conePerStim(conePerStim > 0));  % [1;2;3]

% Thickness groups: 27 unique widthPx values → 9 per group
widthPerStim = ALLTAB(1:nStim, 7);
uWidths = sort(unique(widthPerStim(widthPerStim > 0)));
assert(numel(uWidths) == 27, 'Expected 27 unique widthPx values, got %d.', numel(uWidths));

% 72 stimuli each
groupMasks = { ...
    true(nStim,1), ...                          % pooled
    ismember(widthPerStim, uWidths(1:9)), ...    % thin
    ismember(widthPerStim, uWidths(10:18)), ...  % medium
    ismember(widthPerStim, uWidths(19:27)) };    % thick

% File paths
tallFile   = fullfile(cfg.resultsDir, 'Tall_thick.mat');
snrFile    = fullfile(cfg.resultsDir, 'SNRnorm_thick.mat');
hiresFile  = fullfile(cfg.resultsDir, 'R_hires_thick.mat');
attOutFile = fullfile(cfg.resultsDir, 'OUT_attention_thick.mat');

%% Build TALL file if it does not exist yet - used code from analysis folder
% TALL = struct(stims x 3) [stimNum, widthPx, T]
% T = table(units x 19) [Rf, x_px, y_px, center_color (color in RF), assignment
% (T,D,BG), overlap, inBounds, dist_to_nearest_color_px, along, proj_x,
% proj_y, perp_signed, r_s, theta_s_deg, arc_isInner_edge, arc_frac_edge,
% along_FC, perp_signed_GC, r_s_GC]
if ~exist(tallFile, 'file')
    fprintf('Building Tall for %d stimuli...\n', nStim);
    Tall = build_all_stim_tables(ALLCOORDS, ALLTAB, x_rf_all, y_rf_all);
    save(tallFile, 'Tall', '-v7.3');
    fprintf('Tall saved: %s\n', tallFile);
else
    fprintf('Loading Tall...\n');
    S = load(tallFile, 'Tall');  Tall = S.Tall;
end

%% Check for equal stimulus representation
% Histogram of stimulus thickness across stimulu
figure; hold on;

colors = [0 0 1; 0 1 0; 1 0 0];   % blue, green, red
groupNames = {'Thin', 'Medium', 'Thick'};

for g = 1:nGroups
    mask = groupMasks{g+1};                  % logical/binary vector over stimuli 1:216
    thickness_g = ALLTAB(mask==1, 7);        % thickness values for stimuli in this group

    histogram(thickness_g, 'FaceColor', colors(g,:), ...
        'FaceAlpha', 0.5, 'EdgeColor', 'none', 'BinWidth',1);
end

xlabel('Thickness (px)');
ylabel('Number of Stimuli');
title('Stimulus Thickness Distribution by Group');
legend(groupNames);
hold off;

% Bar graph for number of trials per group
nGroups = 3;
groupCounts = zeros(1, nGroups);

for g = 1:nGroups
    mask = groupMasks{g+1};
    stimInGroup = find(mask);
    groupCounts(g) = sum(ismember(ALLMAT(:,1), stimInGroup));
end

figure;
b = bar(groupCounts, 'FaceColor', 'flat');
b.CData(1,:) = [0 0 1];   % blue  - thin
b.CData(2,:) = [0 1 0];   % green - medium
b.CData(3,:) = [1 0 0];   % red   - thick

set(gca, 'XTickLabel', {'Thin', 'Medium', 'Thick'});
ylabel('Stimulus Count');
title('Stimulus Count per Group');

% Look at average responses
normMUA = m1.normMUA;

% Set pref
thickness = 2;
location = "target";
units = 1:512;

% Find units that correspond
n_tot = [];
avg_stims = nan(size(ALLTAB,1), length(tb));
for stim = 1:size(ALLTAB,1)
    mask = ismember(Tall(stim).T.RF, units) & Tall(stim).T.assignment == location;
    n = sum(mask);
    n_tot = [n_tot, n];
    if n > 0
        avg_stims(stim,:) = squeeze(nanmean(normMUA(mask, stim, :), 1));
    end
end

% Plot weighted avg
valid = n_tot > 0;                          % exclude stimuli with no trials (all-NaN rows)

weights = n_tot(valid)';                    % column vector of weights, [nValidStims x 1]
data = avg_stims(valid, :);                 % [nValidStims x length(tb)]

avg = sum(data .* weights, 1) / sum(weights);  % weighted mean across stimuli, per timepoint

figure;
plot(tb, avg, 'LineWidth', 1.5);
xlim([-50, 500])
xlabel('Time');
ylabel('Average Activity (a.u)');

