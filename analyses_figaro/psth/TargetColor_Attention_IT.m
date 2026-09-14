function OUT = TargetColor_Attention_IT(Monkey)
% TARGETCOLOR_ATTENTION_IT
% Tests whether IT units are tuned for the color of the attended (target)
% capsule, independent of where that capsule sits in the scene.
%
% For each unit the mean response is averaged across all stimuli where the
% target is yellow, and separately for purple, using complementary pairs
% (geometry-matched stimuli that swap the target/distractor color assignment)
% to cancel out spatial confounds.  No per-unit normalization is applied:
% the input data (normMUA) is already normalized.
%
% P.gateVisualResponsive controls site selection:
%   true  — only units with bestSNR > P.visualSNRthr across color/time bins
%   false — all IT units

if nargin < 1 || isempty(Monkey)
    Monkey = 2;  % 1 = Nilson, 2 = Figaro
end

%% Settings
P = struct();
P.Monkey = Monkey;
P.gateVisualResponsive = true;
P.visualSNRthr         = 0.7;
P.earlyWindowMs        = [50 200];  % window used to classify preferred color

cfg = config_figaro();

if Monkey == 1
    monkeySuffix = "N";
    tallFile     = 'Tall_IT_lines_N.mat';
    respFile     = 'Resp_capsules_N_d12.mat';
    snrFile      = 'SNR_capsules_N_d12.mat';
elseif Monkey == 2
    monkeySuffix = "F";
    tallFile     = 'Tall_IT_lines_F.mat';
    respFile     = 'Resp_capsules_F_d12.mat';
    snrFile      = 'SNR_capsules_F_d12.mat';
else
    error('TargetColor_Attention_IT:InvalidMonkey', 'Monkey must be 1 or 2.');
end

tallPath = fullfile(cfg.matDir,    tallFile);
respPath = fullfile(cfg.resultsDir, respFile);
snrPath  = fullfile(cfg.resultsDir, snrFile);

assert(exist(tallPath, 'file') == 2, 'Missing %s. Run Line_Stimuli_IT first.', tallPath);
assert(exist(respPath, 'file') == 2, 'Missing %s.', respPath);
assert(exist(snrPath,  'file') == 2, 'Missing %s.', snrPath);

%% Load geometry and responses
Sgeo = load(tallPath);
assert(isfield(Sgeo,'Tall_IT') && isfield(Sgeo,'RFrange') && isfield(Sgeo,'ALLTAB'), ...
    '%s must contain Tall_IT, RFrange, ALLTAB.', tallFile);
Tall_IT = Sgeo.Tall_IT;
RFrange = Sgeo.RFrange(:);
ALLTAB  = Sgeo.ALLTAB;
nIT     = numel(RFrange);
siteRows = (1:nIT).';

R_full  = load_capsules_struct_exclusion_aware(respPath, monkeySuffix, 'cfg', cfg);
R3_full = load_capsules_struct_exclusion_aware(snrPath,  monkeySuffix, 'cfg', cfg);

R_resp = localize_rows_local(R_full,  RFrange);
R3     = localize_rows_local(R3_full, RFrange);

[nIT_check, nStim, nBins] = size(R_resp.meanAct);
assert(nIT_check == nIT, 'Row count mismatch after localization.');
assert(size(R3.meanAct,1) == nIT && size(R3.meanAct,2) == nStim, ...
    '3-bin response dimensions do not match geometry.');

tCenters = mean(double(R_resp.timeWindows), 2);

%% Sort Tall_IT and build target-color label per stimulus
stimNums = arrayfun(@(x) x.stimNum, Tall_IT(:));
[~, ord] = sort(stimNums(:));
TallSorted = Tall_IT(ord);

% ALLTAB column 8: odd index = purple target, even index = yellow target
colIdx = double(ALLTAB(1:nStim, 8));
targetIsYellow = mod(colIdx, 2) == 0;   % logical [nStim × 1]

fprintf('Target color: %d yellow-target, %d purple-target stimuli\n', ...
    sum(targetIsYellow), sum(~targetIsYellow));

%% Build complementary pairs (geometry-matched, color-swapped)
% Within each block of 8 stimuli, positions 1-4 pair with positions 5-8.
pairsA = zeros(nStim/2, 1);
pairsB = zeros(nStim/2, 1);
k = 0;
for a = 1:nStim
    if mod(a-1, 8) < 4
        k = k + 1;
        pairsA(k) = a;
        pairsB(k) = a + 4;
    end
end
pairsA = pairsA(1:k);
pairsB = pairsB(1:k);
assert(all(targetIsYellow(pairsA) ~= targetIsYellow(pairsB)), ...
    'Every complementary pair must swap the target color.');

%% Visual responsiveness gate
SNR = compute_snr_per_color_sites(R3, TallSorted, siteRows, 'Verbose', false);

if P.gateVisualResponsive
    SNRmat = [double(SNR.yellowEarly(siteRows)), double(SNR.yellowLate(siteRows)), ...
              double(SNR.purpleEarly(siteRows)), double(SNR.purpleLate(siteRows))];
    bestSNR  = max(SNRmat, [], 2, 'omitnan');
    keepBase = isfinite(bestSNR) & (bestSNR > P.visualSNRthr);
    gateLabel = sprintf('bestSNR > %.2f', P.visualSNRthr);
else
    keepBase  = true(nIT, 1);
    gateLabel = 'all IT sites';
end
fprintf('Visual gate (%s): %d / %d IT units\n', gateLabel, sum(keepBase), nIT);

%% Per-unit response averaged by target color using geometry-balanced pairs
nTrialsRaw   = R_resp.nTrials;
perSiteTrials = ismatrix(nTrialsRaw) && size(nTrialsRaw,1) == nIT && size(nTrialsRaw,2) == nStim;

muYellow = nan(nIT, nBins);
muPurple = nan(nIT, nBins);

for iSite = 1:nIT
    if ~keepBase(iSite); continue; end

    resp = squeeze(double(R_resp.meanAct(iSite, :, :)));  % [nStim × nBins]
    if size(resp,1) ~= nStim; resp = resp.'; end

    if perSiteTrials
        nTr = double(nTrialsRaw(iSite, :));
    else
        nTr = double(nTrialsRaw(:).');
    end
    nTr(~isfinite(nTr) | nTr < 0) = 0;

    sumY = zeros(nBins, 1);
    sumP = zeros(nBins, 1);
    NY = 0;  NP = 0;

    for ip = 1:numel(pairsA)
        a = pairsA(ip);  b = pairsB(ip);
        nEff = min(nTr(a), nTr(b));
        if nEff < 1 || ~all(isfinite(resp(a,:))) || ~all(isfinite(resp(b,:)))
            continue;
        end

        if targetIsYellow(a)          % a = yellow-target, b = purple-target
            sumY = sumY + nEff * resp(a,:)';
            sumP = sumP + nEff * resp(b,:)';
        else                          % a = purple-target, b = yellow-target
            sumP = sumP + nEff * resp(a,:)';
            sumY = sumY + nEff * resp(b,:)';
        end
        NY = NY + nEff;
        NP = NP + nEff;
    end

    if NY > 0 && NP > 0
        muYellow(iSite, :) = (sumY / NY)';
        muPurple(iSite, :) = (sumP / NP)';
    end
end

%% Classify each unit by preferred target color (early window mean)
earlyBins  = tCenters >= P.earlyWindowMs(1) & tCenters <= P.earlyWindowMs(2);
diffEarly  = mean(muYellow(:, earlyBins) - muPurple(:, earlyBins), 2, 'omitnan');
valid      = keepBase & isfinite(diffEarly);
prefIsYellow = diffEarly > 0;

fprintf('Valid units (keepBase + usable pairs): %d / %d\n', sum(valid), nIT);
fprintf('  prefer yellow target: %d  |  prefer purple target: %d\n', ...
    sum(prefIsYellow & valid), sum(~prefIsYellow & valid));

%% Sort into best / worst target-color response
muBest  = nan(nIT, nBins);
muWorst = nan(nIT, nBins);
muBest( prefIsYellow & valid, :) = muYellow( prefIsYellow & valid, :);
muBest(~prefIsYellow & valid, :) = muPurple(~prefIsYellow & valid, :);
muWorst( prefIsYellow & valid, :) = muPurple( prefIsYellow & valid, :);
muWorst(~prefIsYellow & valid, :) = muYellow(~prefIsYellow & valid, :);

%% Population mean and SEM
mBest    = mean(muBest(valid,:),  1, 'omitnan');
mWorst   = mean(muWorst(valid,:), 1, 'omitnan');
semBest  = std(muBest(valid,:),  0, 1, 'omitnan') ./ sqrt(sum(isfinite(muBest(valid,:)),  1));
semWorst = std(muWorst(valid,:), 0, 1, 'omitnan') ./ sqrt(sum(isfinite(muWorst(valid,:)), 1));

%% Significance test: early-window best-minus-worst across units
diffWin = mean(muBest(valid, earlyBins) - muWorst(valid, earlyBins), 2, 'omitnan');
diffWin = diffWin(isfinite(diffWin));
if numel(diffWin) >= 3
    p = signrank(diffWin, 0);
else
    p = NaN;
    warning('TargetColor_Attention_IT:TooFewUnits', ...
        'Fewer than 3 valid units; significance test skipped.');
end
fprintf('Target-color attention effect: p = %.4g (Wilcoxon signed-rank, N=%d)\n', ...
    p, numel(diffWin));

%% Plot
figure('Color', 'w');
hold on;
sem_patch_local(tCenters, mBest,  semBest,  [0.80 0.15 0.15]);
sem_patch_local(tCenters, mWorst, semWorst, [0.15 0.35 0.85]);
plot(tCenters, mBest,  'Color', [0.80 0.15 0.15], 'LineWidth', 2.2);
plot(tCenters, mWorst, 'Color', [0.15 0.35 0.85], 'LineWidth', 2.2);
xline(0, 'k-');
yline(0, 'k:');
xlabel('Time from stimulus onset (ms)');
ylabel('normMUA');
title(sprintf('IT target-color attention (%s, %s, N=%d, p=%.3g)', ...
    char(monkeySuffix), gateLabel, numel(diffWin), p));
legend({'Best target color', 'Worst target color'}, 'Location', 'best');
grid on;

%% Package output
OUT = struct();
OUT.params         = P;
OUT.monkeySuffix   = monkeySuffix;
OUT.RFrange        = RFrange;
OUT.tCenters       = tCenters;
OUT.targetIsYellow = targetIsYellow;
OUT.keepBase       = keepBase;
OUT.gateLabel      = gateLabel;
OUT.valid          = valid;
OUT.prefIsYellow   = prefIsYellow;
OUT.muYellowBySite = muYellow;
OUT.muPurpleBySite = muPurple;
OUT.muBestBySite   = muBest;
OUT.muWorstBySite  = muWorst;
OUT.meanBest       = mBest;
OUT.meanWorst      = mWorst;
OUT.semBest        = semBest;
OUT.semWorst       = semWorst;
OUT.earlyWindowMs  = P.earlyWindowMs;
OUT.diffWin        = diffWin;
OUT.pWindow        = p;

end

%% ========================= Local helpers =================================

function R_loc = localize_rows_local(R_full, siteGlobal)
R_loc          = R_full;
R_loc.meanAct  = R_full.meanAct(siteGlobal, :, :);
R_loc.meanSqAct = R_full.meanSqAct(siteGlobal, :, :);
if ismatrix(R_full.nTrials) && size(R_full.nTrials,1) >= max(siteGlobal)
    R_loc.nTrials = R_full.nTrials(siteGlobal, :);
else
    R_loc.nTrials = R_full.nTrials;
end
end

function sem_patch_local(t, m, s, col)
t = t(:);  m = m(:);  s = s(:);
ok = isfinite(t) & isfinite(m) & isfinite(s);
if nnz(ok) < 3; return; end
tt = t(ok);  lo = m(ok) - s(ok);  hi = m(ok) + s(ok);
patch([tt; flipud(tt)], [lo; flipud(hi)], col, ...
    'FaceAlpha', 0.15, 'EdgeColor', 'none');
end
