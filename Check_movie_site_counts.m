% Check_movie_site_counts.m
% Reports how many sites pass the SNR/responsiveness gate for each region's
% activity and attention movies, without rendering anything.

cfg = config_figaro();
monkeySuffix = "F";
SNRthr = 0.7;    % V1 and V4
RespThr = 0.7;   % IT (top-k quartet score)
TopKQuartets = 5;
pTDthr = 0.05;
NminMatched = 20;
MinObjectStim = 1;
ExcludeOverlap = true;

resp3binFile = fullfile(cfg.matDir, 'SNR_capsules_F_d12.mat');

fprintf('\n========== Movie site count summary (Figaro) ==========\n\n');

%% ---- V1 ----------------------------------------------------------------
Stall = load(fullfile(cfg.matDir, 'Tall_V1_lines_F.mat'));
Tall_V1 = Stall.Tall_V1;
RFrange_V1 = (1:512).';
nV1 = numel(RFrange_V1);

R3f = load_capsules_struct_exclusion_aware(resp3binFile, monkeySuffix, 'cfg', cfg);
R3 = R3f;
R3.meanAct   = R3f.meanAct(RFrange_V1, :, :);
R3.meanSqAct = R3f.meanSqAct(RFrange_V1, :, :);
if ismatrix(R3f.nTrials) && size(R3f.nTrials,1) >= max(RFrange_V1)
    R3.nTrials = R3f.nTrials(RFrange_V1, :);
else
    R3.nTrials = R3f.nTrials;
end

SNR_V1 = compute_snr_per_color_sites(R3, Tall_V1, RFrange_V1, 'Verbose', false);
SNRmat = [SNR_V1.yellowEarly(RFrange_V1), SNR_V1.yellowLate(RFrange_V1), ...
          SNR_V1.purpleEarly(RFrange_V1), SNR_V1.purpleLate(RFrange_V1)];
bestSNR_V1 = max(SNRmat, [], 2, 'omitnan');

nObjStim_V1 = zeros(nV1,1);
for stim = 1:numel(Tall_V1)
    assign = string(Tall_V1(stim).T.assignment(RFrange_V1));
    nObjStim_V1 = nObjStim_V1 + (assign=="target") + (assign=="distractor");
end
hasObj_V1 = nObjStim_V1 >= MinObjectStim;

OUTtd_V1 = attention_modulation_V1_3bin(R3, Tall_V1, SNR_V1, ...
    struct('v1Sites', RFrange_V1, 'timeIdx', 3, 'excludeOverlap', ExcludeOverlap, 'verbose', false));
matchedN_V1 = OUTtd_V1.wY + OUTtd_V1.wP;

isOnset_V1 = hasObj_V1 & isfinite(bestSNR_V1) & (bestSNR_V1 > SNRthr);
isAtt_V1   = hasObj_V1 & isfinite(OUTtd_V1.pValueTD) & ...
             (OUTtd_V1.pValueTD < pTDthr) & (matchedN_V1 >= NminMatched);

fprintf('V1  (total %d channels)\n', nV1);
fprintf('  Activity movie  — onset-driven (SNR > %.2f):           %d / %d\n', SNRthr, nnz(isOnset_V1), nV1);
fprintf('  Activity movie  — onset OR attention rescue:            %d / %d\n', nnz(isOnset_V1 | isAtt_V1), nV1);
fprintf('  Attention movie — significant (pTD < %.3f):            %d / %d\n', pTDthr, nnz(isAtt_V1), nV1);
fprintf('  Attention movie — visual inclusion (SNR > %.2f):       %d / %d\n\n', SNRthr, nnz(isOnset_V1), nV1);

%% ---- V4 ----------------------------------------------------------------
Sgeo_V4 = load(fullfile(cfg.matDir, 'Tall_V4_lines_F.mat'));
Tall_V4 = Sgeo_V4.Tall_V4;
RFrange_V4 = Sgeo_V4.RFrange(:);
nV4 = numel(RFrange_V4);

R3 = R3f;
R3.meanAct   = R3f.meanAct(RFrange_V4, :, :);
R3.meanSqAct = R3f.meanSqAct(RFrange_V4, :, :);
if ismatrix(R3f.nTrials) && size(R3f.nTrials,1) >= max(RFrange_V4)
    R3.nTrials = R3f.nTrials(RFrange_V4, :);
else
    R3.nTrials = R3f.nTrials;
end

siteRows_V4 = (1:nV4).';
SNR_V4 = compute_snr_per_color_sites(R3, Tall_V4, siteRows_V4, 'Verbose', false);
SNRmat = [SNR_V4.yellowEarly(siteRows_V4), SNR_V4.yellowLate(siteRows_V4), ...
          SNR_V4.purpleEarly(siteRows_V4), SNR_V4.purpleLate(siteRows_V4)];
bestSNR_V4 = max(SNRmat, [], 2, 'omitnan');

nObjStim_V4 = zeros(nV4,1);
for stim = 1:numel(Tall_V4)
    assign = string(Tall_V4(stim).T.assignment(siteRows_V4));
    nObjStim_V4 = nObjStim_V4 + (assign=="target") + (assign=="distractor");
end
hasObj_V4 = nObjStim_V4 >= MinObjectStim;

OUTtd_V4 = attention_modulation_V1_3bin(R3, Tall_V4, SNR_V4, ...
    struct('v1Sites', siteRows_V4, 'timeIdx', 3, 'excludeOverlap', ExcludeOverlap, 'verbose', false));
matchedN_V4 = OUTtd_V4.wY + OUTtd_V4.wP;

isOnset_V4 = hasObj_V4 & isfinite(bestSNR_V4) & (bestSNR_V4 > SNRthr);
isAtt_V4   = hasObj_V4 & isfinite(OUTtd_V4.pValueTD) & ...
             (OUTtd_V4.pValueTD < pTDthr) & (matchedN_V4 >= NminMatched);

fprintf('V4  (total %d channels)\n', nV4);
fprintf('  Activity movie  — onset-driven (SNR > %.2f):           %d / %d\n', SNRthr, nnz(isOnset_V4), nV4);
fprintf('  Activity movie  — onset OR attention rescue:            %d / %d\n', nnz(isOnset_V4 | isAtt_V4), nV4);
fprintf('  Attention movie — significant (pTD < %.3f):            %d / %d\n', pTDthr, nnz(isAtt_V4), nV4);
fprintf('  Attention movie — visual inclusion (SNR > %.2f):       %d / %d\n\n', SNRthr, nnz(isOnset_V4), nV4);

%% ---- IT ----------------------------------------------------------------
Sgeo_IT = load(fullfile(cfg.matDir, 'Tall_IT_lines_F.mat'));
Tall_IT = Sgeo_IT.Tall_IT;
RFrange_IT = Sgeo_IT.RFrange(:);
nIT = numel(RFrange_IT);

R3 = R3f;
R3.meanAct   = R3f.meanAct(RFrange_IT, :, :);
R3.meanSqAct = R3f.meanSqAct(RFrange_IT, :, :);
if ismatrix(R3f.nTrials) && size(R3f.nTrials,1) >= max(RFrange_IT)
    R3.nTrials = R3f.nTrials(RFrange_IT, :);
else
    R3.nTrials = R3f.nTrials;
end

siteRows_IT = (1:nIT).';
SNR_IT = compute_snr_per_color_sites(R3, Tall_IT, siteRows_IT, 'Verbose', false);

Sel = Attention_Histogram_IT_RFm(2, struct( ...
    'PlotFigure', false, ...
    'timeIdx3', 3, ...
    'pThresh', pTDthr, ...
    'excludeOverlap', ExcludeOverlap, ...
    'MinObjectStim', MinObjectStim, ...
    'RespThr', RespThr, ...
    'TopKQuartets', TopKQuartets));

keep_IT  = Sel.keep(:);
isSig_IT = Sel.isSig(:);

fprintf('IT  (total %d channels)\n', nIT);
fprintf('  Activity movie  — responsive (top-%d quartet score > %.2f): %d / %d\n', ...
    TopKQuartets, RespThr, nnz(keep_IT), nIT);
fprintf('  Attention movie — kept gate same as activity:               %d / %d\n', nnz(keep_IT), nIT);
fprintf('  Attention movie — significant within kept (pTD < %.3f):    %d / %d kept\n\n', ...
    pTDthr, nnz(isSig_IT), nnz(keep_IT));

fprintf('=======================================================\n\n');
