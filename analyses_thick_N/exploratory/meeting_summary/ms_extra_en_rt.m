%% ms_extra_en_rt.m
% Extra analysis for the meeting: does the single-trial elastic-net attention
% signal predict saccade RT? Monkey N, thick2, 'margin' rule.
% Held-out decoder scores are rebuilt exactly as en_decode.m ('late' read-out):
% same folds (R.folds), selected alpha/lambda refitted per training fold, late
% weights applied to every 10-ms bin of the test trials, averaged over repeats.
% Scores and RT are both residualised within stimulus (RT also within block), so
% width/geometry differences in RT or decodability cannot create a correlation.
% Spearman rho(t) per bin over non-anticipatory trials; permutation null shuffles
% residual RT within block x stimulus (familywise threshold = max |rho| 0-500 ms).
% Output: meeting_summary/extra_en_rt_N.mat + Fig5_extra_EN_singletrial_RT.png
S = ms_style();
RULE = 'margin';  NPERM = 1000;  ANT_MS = 100;
cfg = config_thick();
C = load(fullfile(cfg.resultsDir, 'signed_decoder', 'sd_cache.mat'));
E = load(fullfile(cfg.resultsDir, 'elastic_net_decoder', 'en_results_N.mat'), 'RES', 'P');
ST = load(fullfile(cfg.resultsDir, 'saccade_rt', 'sacc_times_N.mat'), 'S');  ST = ST.S.thick2;
RT0 = load(fullfile(cfg.resultsDir, 'saccade_rt', 'rt_results_thick2.mat'), 'RES', 'tC');
Pd = E.P;
tC = C.tC;  nB = numel(tC);
baseM = tC > Pd.BASE(1) & tC < Pd.BASE(2);  lateM = tC > Pd.LATE(1) & tC < Pd.LATE(2);
nStim = numel(C.PAIR);
cls = ones(nStim, 1);  cls(C.PAIR(:) < (1:nStim)') = -1;
rng(20261015, 'twister');

OUT = struct();
for ai = 1:3
    R = [];
    for k = 1:size(E.RES, 1)
        if strcmp(E.RES(k, ai).R.rule, RULE), R = E.RES(k, ai).R; end
    end
    if strcmp(RULE, 'strict'), Wall = C.Wstrict; else, Wall = C.Wmargin; end
    cand = R.cand;
    Wa = double(Wall(cand, :));
    keepTr = any(Wa(:, C.TR.stim) ~= 0, 1)';
    assert(isequal(C.TR.row(keepTr), R.trialRow), 'trial set differs from en_decode');
    stim = C.TR.stim(keepTr);  day = C.TR.day(keepTr);
    tierV = C.tier(stim);  tierV = tierV(:);  cV = cls(stim);
    nTr = numel(stim);  nU = numel(cand);
    Xa = double(C.X(cand, keepTr, :));
    Xa = Xa - mean(Xa(:, :, baseM), 3);
    Wt = Wa(:, stim);
    Ssc = zeros(nTr, nB);
    nRep = size(R.folds, 2);
    for rep = 1:nRep
        for kf = 1:max(R.folds(:, rep))
            tr = R.folds(:, rep) ~= kf;  te = ~tr;
            Z = Wt .* centre_trials(Xa, stim, day, C.PAIR, tr);
            Zl = mean(Z(:, :, lateM), 3);
            Ftr = (cV(tr)' .* Zl(:, tr))';
            b = lassoglm(Ftr, cV(tr) == 1, 'binomial', 'Alpha', R.selAlpha, 'Lambda', R.selLambda, ...
                'Standardize', true, 'Weights', balance_weights(tierV(tr), cV(tr)));
            Ssc(te, :) = Ssc(te, :) + squeeze(sum(Z(:, te, :) .* b, 1)) / nRep;
        end
    end
    accCheck = mean(mean(Ssc(:, lateM) > 0, 2));

    % ---- RT, residualised ----
    rows = R.trialRow;
    assert(all(ST.correct(rows) == 1));
    rt = ST.rt_go_ms(rows);  blk = ST.day(rows) * 10 + ST.block(rows);
    isAnt = rt < ANT_MS;  na = ~isAnt & isfinite(rt);
    rres = nan(nTr, 1);
    [~, ~, gb] = unique(blk(na));  [~, ~, gs] = unique(stim(na));
    r = rt(na) - mean(rt(na));
    for it = 1:50
        mb = accumarray(gb, r, [], @mean);  r = r - mb(gb);
        ms = accumarray(gs, r, [], @mean);  r = r - ms(gs);
    end
    rres(na) = r;
    % scores residualised within stimulus (all correct trials)
    Sres = Ssc;
    for s = unique(stim)'
        k = stim == s;  Sres(k, :) = Ssc(k, :) - mean(Ssc(k, :), 1);
    end

    % ---- rho(t) and permutation null ----
    idx = find(na);
    Rs = tiedrank_cols(Sres(idx, :));
    rr = tiedrank(rres(idx));
    rho = corr(Rs, rr);
    strata = findgroups(blk(idx), stim(idx));
    post = tC > 0 & tC < 500;
    nullMax = nan(NPERM, 1);  nullLate = nan(NPERM, 1);  nullBlk = nan(NPERM, 1);
    sLate = mean(Sres(idx, lateM), 2);  rhoLate = corr(sLate, rres(idx), 'Type', 'Spearman');
    % control: late score also residualised within block (removes slow drift shared by score and RT)
    sBlk = sLate;  gB = findgroups(blk(idx));  gS2 = findgroups(stim(idx));
    for it = 1:20
        mb = accumarray(gB, sBlk, [], @mean);  sBlk = sBlk - mb(gB);
        ms = accumarray(gS2, sBlk, [], @mean);  sBlk = sBlk - ms(gS2);
    end
    rhoBlk = corr(sBlk, rres(idx), 'Type', 'Spearman');
    for p = 1:NPERM
        rp = permute_within(rr, strata);
        q = corr(Rs, rp);
        nullMax(p) = max(abs(q(post)));
        nullLate(p) = corr(sLate, rp, 'Type', 'Spearman');
        nullBlk(p) = corr(sBlk, rp, 'Type', 'Spearman');
    end
    thr = prctile(nullMax, 95);
    pLate = mean(abs(nullLate) >= abs(rhoLate));  pBlk = mean(abs(nullBlk) >= abs(rhoBlk));

    % ---- late score by RT group (ANT, Q1-Q4 of residual RT) ----
    qE = prctile(rres(idx), [0 25 50 75 100]);  qE([1 end]) = [-inf inf];
    lab = zeros(nTr, 1);  lab(isAnt) = 1;  lab(idx) = 1 + discretize(rres(idx), qE);
    sLateAll = mean(Sres(:, lateM), 2);
    sdL = std(sLateAll);
    grpM = nan(1, 5);  grpCI = nan(2, 5);
    for g = 1:5
        v = sLateAll(lab == g) / sdL;
        grpM(g) = mean(v);
        bs = bootstrp(2000, @mean, v);  grpCI(:, g) = prctile(bs, [2.5 97.5]);
    end
    aucAnt = auc_fast(sLateAll, isAnt);
    % anticipatory vs rest permutation within stimulus
    nullA = nan(NPERM, 1);  gS = findgroups(stim);
    for p = 1:NPERM, nullA(p) = auc_fast(sLateAll, permute_within(double(isAnt), gS) > 0); end
    pAnt = mean(abs(nullA - 0.5) >= abs(aucAnt - 0.5));

    OUT(ai).area = S.area{ai};  OUT(ai).rho = rho;  OUT(ai).thr = thr;  OUT(ai).rhoLate = rhoLate;
    OUT(ai).pLate = pLate;  OUT(ai).rhoBlk = rhoBlk;  OUT(ai).pBlk = pBlk;  OUT(ai).grpM = grpM;  OUT(ai).grpCI = grpCI;  OUT(ai).nNA = numel(idx);
    OUT(ai).nAnt = nnz(isAnt);  OUT(ai).aucAnt = aucAnt;  OUT(ai).pAnt = pAnt;  OUT(ai).accCheck = accCheck;
    OUT(ai).rhoTmpl = RT0.RES(ai).rhoRT;  OUT(ai).thrTmpl = RT0.RES(ai).rhoThr;  OUT(ai).nUnits = nnz(R.finalBeta);
    OUT(ai).sigBins = tC(abs(rho) > thr & post);
    fprintf(['[%s] %d units, %d non-antic. trials (%d antic.), late acc check %.3f | late rho(score,RT) %+.3f P=%.3f | ' ...
        'within-block control %+.3f P=%.3f | FWE thr %.3f, sig bins %s | ANT AUC %.3f P=%.3f | late score Q1..Q4 %s\n'], S.area{ai}, nU, numel(idx), nnz(isAnt), ...
        accCheck, rhoLate, pLate, rhoBlk, pBlk, thr, mat2str(OUT(ai).sigBins'), aucAnt, pAnt, mat2str(grpM(2:5), 2));
end
save(fullfile(S.outDir, 'extra_en_rt_N.mat'), 'OUT', 'tC', 'RULE', 'NPERM', 'ANT_MS');

%% ---- figure ----
f = figure('Units', 'centimeters', 'Position', [2 2 32 14], 'Color', 'w', 'Visible', 'off');
for ai = 1:3
    o = OUT(ai);
    ax = ms_axes(f, [0.06 + (ai - 1) * 0.165, 0.16, 0.135, 0.62], S);
    patch(ax, [-100 500 500 -100], [-1 -1 1 1] * o.thr, [0.93 0.93 0.93], 'EdgeColor', 'none');
    plot(ax, [-100 500], [0 0], '-', 'Color', S.light);
    plot(ax, RT0.tC, movmean(o.rhoTmpl, 3), '-', 'Color', S.sd, 'LineWidth', 1.3);
    plot(ax, tC, movmean(o.rho, 3), '-', 'Color', S.en, 'LineWidth', 1.8);
    sig = abs(o.rho) > o.thr & tC > 0 & tC < 500;
    plot(ax, tC(sig), -0.185 * ones(nnz(sig), 1), 's', 'MarkerSize', 3, 'MarkerFaceColor', S.en, 'MarkerEdgeColor', 'none');
    xlim(ax, [-100 500]);  ylim(ax, [-0.2 0.12]);  set(ax, 'XTick', 0:200:400);
    title(ax, o.area, 'FontSize', 11, 'FontWeight', 'bold');
    xlabel(ax, 'Time from stimulus (ms)');
    if ai == 1
        ylabel(ax, {'\rho (attention score, residual RT)', '\leftarrow more attention = faster saccade'});
        text(ax, -90, -0.115, 'elastic net', 'Color', S.en, 'FontName', S.font, 'FontSize', 8.5, 'VerticalAlignment', 'top');
        text(ax, -90, -0.135, 'template (previous)', 'Color', S.sd, 'FontName', S.font, 'FontSize', 8.5, 'VerticalAlignment', 'top');
        text(ax, -90, -0.165, 'grey band: 95% familywise null', 'Color', S.grey, 'FontName', S.font, 'FontSize', 7.5);
        ms_letter(f, ax, 'a', S, 0.045);
    else
        set(ax, 'YTickLabel', []);
    end
    text(ax, 490, 0.115, sprintf('late \\rho %+.3f, P %s\nwithin block %+.3f, P %s', o.rhoLate, pfmt(o.pLate), o.rhoBlk, pfmt(o.pBlk)), 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8);
end
ax = ms_axes(f, [0.58 0.16 0.38 0.62], S);
off = [-0.22 0 0.22];  acol = [0.30 0.30 0.30; 0.45 0.25 0.60; 0.80 0.35 0.20];
gl = {'antic.', 'Q1 fast', 'Q2', 'Q3', 'Q4 slow'};
plot(ax, [0.5 5.5], [0 0], '-', 'Color', S.light);
hh = gobjects(3, 1);
for ai = 1:3
    o = OUT(ai);
    x = (1:5) + off(ai);
    for g = 1:5, plot(ax, [x(g) x(g)], o.grpCI(:, g), '-', 'Color', acol(ai, :), 'LineWidth', 1); end
    plot(ax, x(2:5), o.grpM(2:5), '-', 'Color', acol(ai, :), 'LineWidth', 1.3);
    hh(ai) = plot(ax, x, o.grpM, 'o', 'MarkerFaceColor', acol(ai, :), 'MarkerEdgeColor', 'w', 'MarkerSize', 7);
end
plot(ax, [1.5 1.5], [-1 1], ':', 'Color', S.grey);
xlim(ax, [0.5 5.5]);  ylim(ax, [-0.4 0.35]);  set(ax, 'XTick', 1:5, 'XTickLabel', gl);
ylabel(ax, 'Late attention score (300-500 ms, SD units)');
legend(ax, hh, S.area, 'Location', 'northeast', 'Box', 'off', 'FontSize', 8.5);
title(ax, 'Attention score by saccade-RT group (correct trials)', 'FontSize', 10, 'FontWeight', 'normal');
ms_letter(f, ax, 'b', S, 0.05);

ms_header(f, S, '5  Extra: stronger single-trial attention -> faster saccade  (Nilson, thick2, elastic net)', ...
    sprintf(['Late-window rho(attention score, RT), within stimulus and block: V1 %+.3f (P %s), V4 %+.3f (P %s), IT %+.3f (P %s). ' ...
     'Small but consistent; anticipatory saccades show no relation; the previous template decoder gives the same picture.'], ...
     OUT(1).rhoLate, pfmt(OUT(1).pLate), OUT(2).rhoLate, pfmt(OUT(2).pLate), OUT(3).rhoLate, pfmt(OUT(3).pLate)));
annotation(f, 'textbox', [0.02 0.0 0.96 0.05], 'String', ...
    ['Held-out elastic-net scores (en_decode folds, late weights applied per 10-ms bin, 30-ms smoothing). P: residual RT permuted within block x stimulus (' ...
     num2str(NPERM) 'x). b: mean +/- 95% trial-bootstrap CI; Q1-Q4 = quartiles of residual RT among non-anticipatory trials.'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'Interpreter', 'none');
ms_save(f, S, 'Fig5_extra_EN_singletrial_RT');
close(f);

%% ---- helpers (centre_trials / balance_weights as en_decode.m) ----
function Xt = centre_trials(Xa, stim, day, PAIR, tr)
Xc = Xa;
for d = unique(day)'
    r = day == d;
    Xc(:, r, :) = Xa(:, r, :) - mean(Xa(:, r & tr, :), 2);
end
[nU, ~, nB] = size(Xa);
Mst = nan(nU, numel(PAIR), nB);
for s = unique(stim)'
    r = tr & stim == s;
    if any(r), Mst(:, s, :) = mean(Xc(:, r, :), 2); end
end
Img = 0.5 * (Mst + Mst(:, PAIR, :));
Xt = Xc - Img(:, stim, :);
Xt(~isfinite(Xt)) = 0;
end

function w = balance_weights(tierV, cV)
w = zeros(size(cV));  n = numel(cV);
cells = false(3, 2);
for t = 1:3, for c = 1:2, cells(t, c) = any(tierV == t & cV == 2 * c - 3); end, end
for t = 1:3
    for c = 1:2
        r = tierV == t & cV == 2 * c - 3;
        if any(r), w(r) = n / (nnz(cells) * nnz(r)); end
    end
end
end

function R = tiedrank_cols(X)
R = zeros(size(X));
for j = 1:size(X, 2), R(:, j) = tiedrank(X(:, j)); end
end

function y = permute_within(x, strata)
y = x;
for g = unique(strata)'
    k = find(strata == g);
    y(k) = x(k(randperm(numel(k))));
end
end

function a = auc_fast(score, isPos)
r = tiedrank(score);  nP = nnz(isPos);  nN = numel(score) - nP;
a = (sum(r(isPos)) - nP * (nP + 1) / 2) / (nP * nN);
end

function s = pfmt(p)
if p < 0.001, s = '< 0.001'; else, s = sprintf('= %.3f', p); end
end
