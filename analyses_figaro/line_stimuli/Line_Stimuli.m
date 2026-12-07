% 11 Feb 2026 The script generates the stimuli of the line task
% - allows analysis of V1 RFs
% - computes the position of the RFs in pixels and GCs, for every stimulus (N=384)
% - saves the result to a structure Tall_V1, to a file

% the #trials is the same in ALLMAT and in normMUA, so the most important stuff is the meaning of the 10 columns, which is the following:
% 1. #of trial (ignore)
% 2. #array (the number of the target array of this trial)
% 3. #cones(= the distance from the first cue in RFs)
% 4. #attention(2=attention ON the RF)
% 5. #dir (ignore)
% 6. #angle (ignore)
% 7. #array_RF_sz (= the size of the RF)
% 8. #color (= green or purple, I don't remember rn which was which)
% 9. #correct (=1 is a correct trial)
% 10. session/day for Figaro (=1 is the first day, and so on)
% 11. N/A for Figaro

% 'THINGS'      : THINGS dataset (pixel offsets from fixation)
% 'sn_contour'  : Sparse-noise contour RF (visual degrees → converted to pixels)
% 'sn_gaussian' : Sparse-noise Gaussian RF (visual degrees → converted to pixels)
RFDataset = 'THINGS';

Monkey = 2; % 1 for Nilson, 2 for Figaro
TabFile = "ObjAtt_lines_monkeyF_20240402_B1";
cfg = config_figaro();
Dir = cfg.repoRoot;
LogDir = cfg.logsDir;

cd(Dir);
load(fullfile(LogDir, TabFile));   % load ALLCOORDS
load(fullfile(LogDir, 'RANDTAB_lines_monkeyF_BMP.mat'));
% Thsi file only contains information about Jan 31st and Feb 1st - see EvalRANDTAB.m

% here we need to evaluate RANDTAB to know
% - the curve thickness ALLTAB(stimNum, 7) and
% - the color of all curves ALLTAB(stimNum, 8): If it is odd (1): colFig = green and colBack = purple.
% now let us have a look at ALLMAT
BmpDir = cfg.repoRoot;
StimDir = cfg.stimDir;

if Monkey == 1
    m1 = matfile(fullfile(cfg.dataRoot, 'Mr Nilson', 'ObjAtt_lines_normMUA.mat'));
    m2 = matfile(fullfile(cfg.dataRoot, 'Mr Nilson', 'ObjAtt_lines_MUA_trials.mat'));
    SNR = m1.SNR;
    [NChansGlob,NTrialsGlob,NTimesGlob] = size(m1, 'normMUA');
    ALLMAT = m2.ALLMAT;
    tb=m2.tb;
    ReadPerTrial = 1; % necessary because I can't load normMUA at once.
    V1 = 1:512; V4 = 513:768; IT = 769:1024;
    pixPerDeg  = 25.86;   % lines session logs (was 44.82 = screen width in deg)
    thingsFile = fullfile(cfg.priorDir, 'THINGS_RF1s_N.mat');
    snFile     = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\maureen_mapping\20250131_monkeyN_sparsenoise_RF.mat';
else
    m1 = matfile(fullfile(cfg.dataRoot, 'Figaro', 'ObjAtt_lines_normMUA.mat'));
    m2 = matfile(fullfile(cfg.dataRoot, 'Figaro', 'ObjAtt_lines_MUA_trials.mat'));
    SNR = m1.SNR;
    [NChansGlob,NTrialsGlob,NTimesGlob] = size(m1, 'normMUA');
    ALLMAT = m2.ALLMAT;
    tb=m2.tb;
    ReadPerTrial = 1; % necessary because I can't load normMUA at once.
    V1 = 1:512; IT = 513:832; V4 = 833:1024;
    pixPerDeg  = 22.85;   % lines session logs (was 38.05 = screen width in deg)
    thingsFile = fullfile(cfg.priorDir, 'THINGS_RF1s_F.mat');
    snFile     = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\maureen_mapping\20240607_monkeyF_sparsenoise_RF.mat';
end

% Look at the relevant arrays in this monkey. Try out array 1
%% ALLMAT(5,:) % stimulus 17 is for array 1 and has 4 GC, it should be on the distractor

%% ---- Load RF centers (pixel offsets from fixation) ----
switch RFDataset
    case 'THINGS'
        rfData   = load(thingsFile, 'all_centrex', 'all_centrey');
        x_rf_all = rfData.all_centrex(:);
        y_rf_all = rfData.all_centrey(:);
    case 'sn_contour'
        S        = load(snFile, 'RF');
        x_rf_all = S.RF.centerx(:)        * S.RF.pixperdeg;
        y_rf_all = S.RF.centery(:)        * S.RF.pixperdeg;
    case 'sn_gaussian'
        S        = load(snFile, 'RF');
        x_rf_all = S.RF.gauss_centerx(:) * S.RF.pixperdeg;
        y_rf_all = S.RF.gauss_centery(:) * S.RF.pixperdeg;
end
N = numel(x_rf_all);
V1 = V1(V1 <= N);

% All V1 RFs ---
RFrange = V1;
x_rf = x_rf_all(RFrange); y_rf = y_rf_all(RFrange);

% RF analysis
stimNum = 39;
T = rf_table_target_distractor(ALLCOORDS, ALLTAB, stimNum, x_rf, y_rf);
idxNaN = isnan(T.x_px) | isnan(T.y_px);
T.assignment(idxNaN) = "NaN";
T = add_arm_projection_metrics(T, ALLCOORDS, stimNum);  % now T has along/proj/perp_signed
T = add_polar_about_s(T, ALLCOORDS, stimNum, 'OnlyBackground', true);
T = add_arc_about_s_edges(T, ALLCOORDS, ALLTAB, stimNum);
[T, widthPx] = add_GC_normalization(T, ALLTAB, stimNum);

% Example: inspect only object RFs
% Tobj = T(T.assignment=="target" | T.assignment=="distractor", :);
% disp(Tobj(10, {'RF','assignment','along','perp_signed','proj_x','proj_y','along_GC','perp_signed_GC'}));
% plot_stim_with_RFs(ALLCOORDS, ALLTAB, stimNum, x_rf(74), y_rf(74));


plot_stim_with_RFs(ALLCOORDS, ALLTAB, stimNum, x_rf(T.inBounds), y_rf(T.inBounds));

% build the table with all RF placements across 384 stimuli, only based on
% ALLCOORDS and ALLTAB, right now only for day 1 and 2

Tall_V1 = build_all_stim_tables(ALLCOORDS, ALLTAB, x_rf, y_rf);
save(fullfile(cfg.matDir, 'Tall_V1_lines_F.mat'), 'Tall_V1', 'RFDataset');

% after this: find all trials
