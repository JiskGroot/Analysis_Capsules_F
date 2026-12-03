function OUT = Attention_ColorPref_Line_Stimuli_IT_RFm(Monkey)
% ATTENTION_COLORPREF_LINE_STIMULI_IT_RFM
% Target-color attentional modulation for IT neurons, independent of RF.
%
% Rather than using the RF center to determine which capsule color a unit
% "sees," this analysis labels each stimulus by the color of the globally
% cued (attended) target capsule and asks whether IT units respond
% differently when yellow vs purple is the attended object.
%
% Within each block of 8 stimuli, stim a and stim a+4 show the same
% capsule geometry but swap which color is the cued target.  Responses are
% balanced by min(nTrials) across the pair to cancel spatial confounds.
%
% Classification of preferred target color uses the 50-100 ms onset window.
%
% Conditions:
%   Best  = preferred target color is the cued/attended object
%   Worst = non-preferred target color is the cued/attended object

%% Settings
P = struct();
if nargin < 1 || isempty(Monkey); Monkey = 1; end
P.Monkey = Monkey;                  % 1 = Figaro, 2 = Figaro
P.respCapsulesFileN  = 'Resp_capsules_F_d12.mat';
P.respCapsulesFileF  = 'Resp_capsules_F_d12.mat';
P.snrFileN           = 'SNR_capsules_F_d12.mat';
P.snrFileF           = 'SNR_capsules_F_d12.mat';
P.gateVisualResponsive = true;
P.visualSNRthr         = 0.7;
P.classifyWindowMs     = [200 500];  % initial onset window for color preference
P.plotSem    = true;
P.plotFigure = true;
P.saveResult = true;

cfg = config_figaro();

%% Monkey-specific file names
if P.Monkey == 1
    monkeySuffix = "F";
    tallFile = 'Tall_IT_lines_N.mat';
    respFile = P.respCapsulesFileN;
    snrFile  = P.snrFileN;
elseif P.Monkey == 2
    monkeySuffix = "F";
    tallFile = 'Tall_IT_lines_F.mat';
    respFile = P.respCapsulesFileF;
    snrFile  = P.snrFileF;
else
    error('Attention_ColorPref_Line_Stimuli_IT_RFm:InvalidMonkey', ...
        'P.Monkey must be 1 (Figaro) or 2 (Figaro).');
end

tallPath = fullfile(cfg.matDir, tallFile);
respPath = fullfile(cfg.matDir, respFile);
if exist(respPath, 'file') ~= 2
    respPath = fullfile(cfg.resultsDir, respFile);
end
snrPath = fullfile(cfg.matDir, snrFile);
if exist(snrPath, 'file') ~= 2
    snrPath = fullfile(cfg.resultsDir, snrFile);
end

assert(exist(tallPath, 'file') == 2, 'Missing %s. Run Line_Stimuli_IT.m first.', tallPath);
assert(exist(respPath, 'file') == 2, 'Missing %s.', respPath);
assert(exist(snrPath,  'file') == 2, 'Missing %s.', snrPath);

%% Load geometry — ALLTAB (or RTAB384 for Figaro) for target-color labels
Sgeo = load(tallPath);
assert(isfield(Sgeo, 'RFrange') && isfield(Sgeo, 'Tall_IT'), ...
    '%s must contain RFrange and Tall_IT.', tallFile);
RFrange = Sgeo.RFrange(:);
Tall_IT = Sgeo.Tall_IT;
if isfield(Sgeo, 'ALLTAB')
    ALLTAB = Sgeo.ALLTAB;
elseif isfield(Sgeo, 'RTAB384')
    ALLTAB = Sgeo.RTAB384;
else
    error('Attention_ColorPref_Line_Stimuli_IT_RFm:NoTabFile', ...
        '%s must contain ALLTAB or RTAB384.', tallFile);
end
nIT      = numel(RFrange);
siteRows = (1:nIT).';

%% Load high-resolution responses and 3-bin SNR responses
R_full  = load_capsules_struct_exclusion_aware(respPath, monkeySuffix, 'cfg', cfg);
R3_full = load_capsules_struct_exclusion_aware(snrPath,  monkeySuffix, 'cfg', cfg);

R_resp = localize_rows_local(R_full,  RFrange);
R3     = localize_rows_local(R3_full, RFrange);

[nIT_check, nStim, nBins] = size(R_resp.meanAct);
assert(nIT_check == nIT, 'Row count mismatch after localization.');
assert(size(R3.meanAct, 1) == nIT && size(R3.meanAct, 2) == nStim, ...
    '3-bin response dimensions do not match IT geometry.');

tCenters = mean(double(R_resp.timeWindows), 2);

%% Visual responsiveness gate
SNR = compute_snr_per_color_sites(R3, Tall_IT, siteRows, 'Verbose', false);

if P.gateVisualResponsive
    SNRmat  = [double(SNR.yellowEarly(siteRows)), double(SNR.yellowLate(siteRows)), ...
               double(SNR.purpleEarly(siteRows)), double(SNR.purpleLate(siteRows))];
    bestSNR = max(SNRmat, [], 2, 'omitnan');
    keepBase = isfinite(bestSNR) & (bestSNR > P.visualSNRthr);
    gateLabel = sprintf('bestSNR > %.2f', P.visualSNRthr);
else
    keepBase  = true(nIT, 1);
    gateLabel = 'all IT sites';
end
fprintf('Visual gate (%s): %d / %d IT units\n', gateLabel, sum(keepBase), nIT);

%% Target-color label per stimulus (col 8: odd = purple target, even = yellow target)
colIdx = double(ALLTAB(1:nStim, 8));
targetIsYellow = mod(colIdx, 2) == 0;
fprintf('Target color: %d yellow-target, %d purple-target stimuli\n', ...
    sum(targetIsYellow), sum(~targetIsYellow));

%% Build complementary pairs: within each block of 8, pair stim a with stim a+4
pairsA = zeros(nStim / 2, 1);
pairsB = zeros(nStim / 2, 1);
k = 0;
for a = 1:nStim
    if mod(a - 1, 8) < 4
        k = k + 1;
        pairsA(k) = a;
        pairsB(k) = a + 4;
    end
end
pairsA = pairsA(1:k);
pairsB = pairsB(1:k);
assert(all(targetIsYellow(pairsA) ~= targetIsYellow(pairsB)), ...
    'Every complementary pair must swap the target color.');

%% Per-unit balanced response by target color
nTrialsRaw    = R_resp.nTrials;
perSiteTrials = ismatrix(nTrialsRaw) && size(nTrialsRaw, 1) == nIT && size(nTrialsRaw, 2) == nStim;

muYellow = nan(nIT, nBins);
muPurple = nan(nIT, nBins);

for iSite = 1:nIT
    if ~keepBase(iSite); continue; end

    resp = squeeze(double(R_resp.meanAct(iSite, :, :)));  % [nStim x nBins]
    if size(resp, 1) ~= nStim; resp = resp.'; end

    if perSiteTrials
        nTr = double(nTrialsRaw(iSite, :));
    else
        nTr = double(nTrialsRaw(:).');
    end
    nTr(~isfinite(nTr) | nTr < 0) = 0;

    sumY = zeros(nBins, 1);  NY = 0;
    sumP = zeros(nBins, 1);  NP = 0;

    for ip = 1:numel(pairsA)
        a = pairsA(ip);
        b = pairsB(ip);
        nEff = min(nTr(a), nTr(b));
        if nEff < 1 || ~all(isfinite(resp(a, :))) || ~all(isfinite(resp(b, :)))
            continue;
        end

        if targetIsYellow(a)
            sumY = sumY + nEff * resp(a, :)';
            sumP = sumP + nEff * resp(b, :)';
        else
            sumP = sumP + nEff * resp(a, :)';
            sumY = sumY + nEff * resp(b, :)';
        end
        NY = NY + nEff;
        NP = NP + nEff;
    end

    if NY > 0 && NP > 0
        muYellow(iSite, :) = (sumY / NY)';
        muPurple(iSite, :) = (sumP / NP)';
    end
end

%% Classify each unit by preferred target color using the 50-100 ms onset window
classifyBins = tCenters >= P.classifyWindowMs(1) & tCenters <= P.classifyWindowMs(2);
assert(any(classifyBins), 'No time bins fall within classification window [%g %g] ms.', ...
    P.classifyWindowMs(1), P.classifyWindowMs(2));

diffClassify = mean(muYellow(:, classifyBins) - muPurple(:, classifyBins), 2, 'omitnan');
valid        = keepBase & isfinite(diffClassify);
prefIsYellow = diffClassify > 0;

fprintf('Valid units (gate + usable pairs): %d / %d\n', sum(valid), nIT);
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
mBest    = mean(muBest(valid, :),  1, 'omitnan');
mWorst   = mean(muWorst(valid, :), 1, 'omitnan');
semBest  = std(muBest(valid, :),  0, 1, 'omitnan') ./ sqrt(sum(isfinite(muBest(valid, :)),  1));
semWorst = std(muWorst(valid, :), 0, 1, 'omitnan') ./ sqrt(sum(isfinite(muWorst(valid, :)), 1));

%% Significance: Wilcoxon signed-rank on classification-window best-minus-worst
if sum(valid) >= 3
    p = signrank(mean(muBest(valid, classifyBins),2), mean(muWorst(valid, classifyBins),2));
else
    p = NaN;
    warning('Attention_ColorPref_Line_Stimuli_IT_RFm:TooFewUnits', ...
        'Fewer than 3 valid units; significance test skipped.');
end
fprintf('Target-color preference (%g-%g ms): p = %.4g (Wilcoxon signed-rank, N=%d)\n', ...
    P.classifyWindowMs(1), P.classifyWindowMs(2), p, sum(valid));

%% Plot
fig = [];
if P.plotFigure
    cBest  = [0.80 0.15 0.15];
    cWorst = [0.15 0.35 0.85];

    fig = figure('Color', 'w', 'NumberTitle', 'off', ...
        'Name', sprintf('IT target-color preference (%s, N=%d)', char(monkeySuffix), sum(valid)));
    ax = axes('Parent', fig);
    hold(ax, 'on');

    if P.plotSem
        addSemPatchLocal(ax, tCenters, mBest,  semBest,  cBest,  0.15);
        addSemPatchLocal(ax, tCenters, mWorst, semWorst, cWorst, 0.12);
    end

    hBest  = plot(ax, tCenters, mBest,  '-', 'Color', cBest,  'LineWidth', 2.2);
    hWorst = plot(ax, tCenters, mWorst, '-', 'Color', cWorst, 'LineWidth', 2.2);
    xline(ax, 0, 'k-');
    yline(ax, 0, 'k:');
    xlabel(ax, 'Time from stimulus onset (ms)');
    ylabel(ax, 'Response (a.u.)');
    title(ax, sprintf('IT target-color preference (%s, %s, N=%d, p=%.3g)', ...
        char(monkeySuffix), gateLabel, sum(valid), p));
    legend(ax, [hBest, hWorst], ...
        sprintf('Best target color (N=%d)',  sum(valid)), ...
        sprintf('Worst target color (N=%d)', sum(valid)), ...
        'Location', 'best');
    grid(ax, 'on');
end

%% Package output
OUT = struct();
OUT.params            = P;
OUT.monkeySuffix      = monkeySuffix;
OUT.RFrange           = RFrange;
OUT.timeCentersMs     = tCenters(:);
OUT.targetIsYellow    = targetIsYellow;
OUT.keepBase          = keepBase;
OUT.gateLabel         = gateLabel;
OUT.valid             = valid;
OUT.prefIsYellow      = prefIsYellow;
OUT.muYellowBySite    = muYellow;
OUT.muPurpleBySite    = muPurple;
OUT.muBestBySite      = muBest;
OUT.muWorstBySite     = muWorst;
OUT.meanBest          = mBest;
OUT.meanWorst         = mWorst;
OUT.semBest           = semBest;
OUT.semWorst          = semWorst;
OUT.classifyWindowMs  = P.classifyWindowMs;
OUT.pClassifyWin      = p;
OUT.figure            = fig;

%% Save figure to monkey-specific IT figure folder
if P.plotFigure && ~isempty(fig) && ishandle(fig)
    if P.Monkey == 1
        figDirIT = fullfile(cfg.resultsDir, 'fig_nilson', 'IT');
    else
        figDirIT = cfg.figDirIT;  % results/fig_figaro/IT
    end
    if ~exist(figDirIT, 'dir'); mkdir(figDirIT); end
    figFile = fullfile(figDirIT, sprintf('attention_targetcolor_IT_%s.png', char(monkeySuffix)));
    print(fig, figFile, '-dpng', '-r150');
    fprintf('Saved figure to: %s\n', figFile);
end

%% Save result MAT
if P.saveResult
    outFile = fullfile(cfg.resultsDir, ...
        sprintf('attention_targetcolor_IT_%s.mat', char(monkeySuffix)));
    save(outFile, 'OUT', '-v7.3');
    fprintf('Saved IT target-color result to: %s\n', outFile);
end

end

%% ========================= Local helpers =================================

function R_loc = localize_rows_local(R_full, siteGlobal)
R_loc           = R_full;
R_loc.meanAct   = R_full.meanAct(siteGlobal, :, :);
R_loc.meanSqAct = R_full.meanSqAct(siteGlobal, :, :);
if ismatrix(R_full.nTrials) && size(R_full.nTrials, 1) >= max(siteGlobal)
    R_loc.nTrials = R_full.nTrials(siteGlobal, :);
else
    R_loc.nTrials = R_full.nTrials;
end
end

function addSemPatchLocal(ax, t, m, s, col, fa)
t = t(:);  m = m(:);  s = s(:);
ok = isfinite(t) & isfinite(m) & isfinite(s);
if nnz(ok) < 3; return; end
tt = t(ok);
lo = m(ok) - s(ok);
hi = m(ok) + s(ok);
patch(ax, [tt; flipud(tt)], [lo; flipud(hi)], col, 'FaceAlpha', fa, 'EdgeColor', 'none');
end
