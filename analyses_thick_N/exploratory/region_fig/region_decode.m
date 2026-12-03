% region_decode.m
% Statistics and population decoding at the fixed RF region (see region_compute.m).
% Run region_compute.m first (MONKEY = 'N' / 'F'). Output: region_results.mat
%
% Confound control
%   * every trial is baseline-corrected with its own pre-stimulus mean (-150-0 ms)
%   * recording day: condition means weight every day equally; for decoding,
%     each unit's trials are centred on their day mean (per bin). In both
%     monkeys the thin-width attended/distractor trials are unevenly spread over
%     days, which made attention decodable before stimulus onset without this.
%   * no test trial is ever used for training (cells too small for a fold leave
%     that unit out of the pseudo-trial instead).
%   * colour x cue position are balanced in every mean and pseudo-trial.
%
% Per area (V1, V4, IT) and width (1x/2x/3x):
%   * unit level: attended (A) / distractor (D) traces, A-D, visual response,
%     late modulation (300-500 ms); within-unit comparisons between widths
%   * A-D latency: half-rise time (first time the 30-ms-smoothed curve reaches
%     50% of its 300-500 ms mean and stays there >= 50 ms); sigmoid midpoint
%     as a check. 95% CI by a bootstrap over recording sites.
%   * population decoding (pseudo-populations, diagonal LDA, 4-fold CV):
%       - attention (is the capsule through the region attended?) per width
%       - width (1x vs 2x vs 3x)
%       - cross-width generalisation of the attention decoder (300-500 ms),
%         features centred per width so overall response level cannot drive it
%     chance: label permutations within colour x cue-position cells, familywise
%     over 0-500 ms.

if ~exist('MONKEY', 'var'), MONKEY = 'N'; end
MONKEY = upper(MONKEY);
if MONKEY == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
outDir = fullfile(cfg.resultsDir, 'region_fig');
if ~exist('UNIT_MODE', 'var'), UNIT_MODE = 'region'; end
if strcmpi(UNIT_MODE, 'array'), sfx = '_array'; else, sfx = ''; end
S = load(fullfile(outDir, ['region_cache' sfx '.mat']));
U = S.U;  tC = S.tC;  meta = S.meta;
m2 = matfile(fullfile(cfg.monkeyDir, cfg.trialsFile));
A  = m2.ALLMAT;
if isfield(cfg, 'dayCol'), dayCol = cfg.dayCol; elseif MONKEY == 'F', dayCol = 10; else, dayCol = 11; end
[~, ~, dayAll] = unique(A(:, dayCol));

P = struct( ...
    'R_DEG',     [0.5 1.0 1.0], ...     % region radius per area (V1, V4, IT), ~RF-size scaled
    'BASE',      [-150 0], ...
    'SMOOTH',    3, ...                 % 30-ms boxcar on single trials before decoding
    'K',         4, ...                 % CV folds
    'NPT_TRAIN', 15, ...                % pseudo-trials per condition (train)
    'NPT_TEST',  5, ...                 % pseudo-trials per condition per fold (test)
    'REPS',      10, ...
    'NBOOT',     200, ...               % site bootstrap of decoding latencies
    'NBOOT_AD',  1000, ...              % site bootstrap of A-D latencies
    'BOOT_REPS', 2, ...
    'NPERM',     100, ...
    'LATE',      [300 500], ...
    'VIS',       [40 120], ...
    'HOLD',      5, ...                 % half-rise must hold for 5 bins (50 ms)
    'SEED',      1);
rng(P.SEED);
baseM = tC > P.BASE(1) & tC < P.BASE(2);
late  = tC > P.LATE(1) & tC < P.LATE(2);
vis   = tC > P.VIS(1)  & tC < P.VIS(2);

RES = struct();
for ai = 1:3
    if strcmpi(UNIT_MODE, 'array')
        sel = find([U.respOK] & [U.area] == ai);              % all responsive channels of the family's array
    else
        sel = find([U.respOK] & [U.area] == ai & [U.distDeg] <= P.R_DEG(ai));
    end
    Ua  = U(sel);
    nU  = numel(Ua);
    R   = struct('area', S.areaNames{ai}, 'nUnits', nU, 'nSites', numel(unique([Ua.ch])), ...
                 'nFam', numel(unique([Ua.fam])), 'R_DEG', P.R_DEG(ai));
    fprintf('[%s %s] %d units, %d sites, %d families\n', MONKEY, R.area, nU, R.nSites, R.nFam);
    if nU < 5
        RES(ai).R = R;  RES(ai).R.tooFew = true;  continue;
    end
    R.tooFew = false;
    siteOf = [Ua.ch];  [~, ~, siteIdx] = unique(siteOf);  nSite = max(siteIdx);

    % ---------- trial data: baseline-corrected, day labels, condition tables ----------
    Xbc = cell(nU, 1);  Xs = cell(nU, 1);  Xd = cell(nU, 1);  dayU = cell(nU, 1);
    condAtt = cell(nU, 3);  condWid = cell(nU, 1);
    T = nan(3, numel(tC), nU);  D = nan(3, numel(tC), nU);
    for u = 1:nU
        x = double(Ua(u).Xn);
        x = x - mean(x(:, baseM), 2);
        Xbc{u} = x;
        dayU{u} = dayAll(Ua(u).trials);
        % decoding input: remove each recording day's mean (per bin) so slow
        % between-day changes cannot carry class information
        xd = x;
        for d = unique(dayU{u})', r = dayU{u} == d;  xd(r, :) = xd(r, :) - mean(xd(r, :), 1);  end
        Xs{u}  = movmean(xd, P.SMOOTH, 2);
        Xd{u}  = xd;
        mk = meta(Ua(u).stim, :);
        for c = 1:3
            % condition means: equal weight per stimulus and per day
            T(c, :, u) = cell_mean(x, mk, dayU{u}, c, 2);
            D(c, :, u) = cell_mean(x, mk, dayU{u}, c, 1);
            condAtt{u, c} = make_cond(mk, ones(size(dayU{u})), @(m, lab) m(:,3) == c & m(:,4) == 3 - lab, 2, ...
                {[1 1], [1 2], [2 1], [2 2]});
        end
        condWid{u} = make_cond(mk, ones(size(dayU{u})), @(m, cl) m(:,3) == cl, 3, ...
            {[1 1 1], [1 1 2], [1 2 1], [1 2 2], [2 1 1], [2 1 2], [2 2 1], [2 2 2]});
    end

    % ---------- unit-level summaries ----------
    R.muA = squeeze(mean(T, 3, 'omitnan'))';  R.muD = squeeze(mean(D, 3, 'omitnan'))';   % nB x 3
    R.semA = squeeze(std(T, 0, 3, 'omitnan'))' / sqrt(nU);  R.semD = squeeze(std(D, 0, 3, 'omitnan'))' / sqrt(nU);
    dAD = T - D;
    R.muAD  = squeeze(mean(dAD, 3, 'omitnan'))';  R.semAD = squeeze(std(dAD, 0, 3, 'omitnan'))' / sqrt(nU);
    R.lateAD   = squeeze(mean(dAD(:, late, :), 2))';                     % nU x 3
    R.visResp  = squeeze(mean((T(:, vis, :) + D(:, vis, :)) / 2, 2))';
    R.lateResp = squeeze(mean((T(:, late, :) + D(:, late, :)) / 2, 2))';
    R.lateMI   = R.lateAD ./ max(R.lateResp, 0.05);
    R.preAD    = squeeze(mean(dAD(:, tC < 0, :), 2))';                   % should be ~0
    R.p_lateAD_31 = signrank(R.lateAD(:,3), R.lateAD(:,1));
    R.p_lateAD_21 = signrank(R.lateAD(:,2), R.lateAD(:,1));
    R.p_lateAD_32 = signrank(R.lateAD(:,3), R.lateAD(:,2));
    R.p_vis_31    = signrank(R.visResp(:,3), R.visResp(:,1));
    R.p_lateMI_31 = signrank(R.lateMI(:,3), R.lateMI(:,1));
    for c = 1:3, R.p_lateAD_vs0(c) = signrank(R.lateAD(:, c)); end
    for c = 1:3
        R.sigAD(:, c) = cluster_signflip(squeeze(dAD(c, :, :))', tC, 2000);
    end

    % ---------- A-D latency, site bootstrap ----------
    R.halfAD = arrayfun(@(c) halfrise(tC, R.muAD(:, c), 0, P.LATE, P.HOLD), (1:3)');
    R.latAD  = arrayfun(@(c) fit_sigmoid(tC, movmean(R.muAD(:, c), 3), 0), (1:3)');
    hb = nan(P.NBOOT_AD, 3);  lb = nan(P.NBOOT_AD, 3);
    for b = 1:P.NBOOT_AD
        w = accumarray(randi(nSite, nSite, 1), 1, [nSite 1]);  wu = w(siteIdx);
        for c = 1:3
            tr = squeeze(dAD(c, :, :)) * wu / sum(wu);
            hb(b, c) = halfrise(tC, tr, 0, P.LATE, P.HOLD);
            if b <= 200, lb(b, c) = fit_sigmoid(tC, movmean(tr, 3), 0); end
        end
    end
    R.halfADB = hb;  R.halfADCI = prctile(hb, [2.5 97.5])';
    R.p_halfAD = [boot_p(hb(:,1) - hb(:,3)), boot_p(hb(:,1) - hb(:,2)), boot_p(hb(:,2) - hb(:,3))];
    R.latADCI = prctile(lb(1:200, :), [2.5 97.5])';
    R.p_latAD = [boot_p(lb(1:200,1) - lb(1:200,3)), boot_p(lb(1:200,1) - lb(1:200,2)), boot_p(lb(1:200,2) - lb(1:200,3))];

    % ---------- decoding ----------
    allU = 1:nU;
    R.accAtt = nan(numel(tC), 3);
    for c = 1:3, R.accAtt(:, c) = decode_pp(Xs, condAtt(:, c), allU, P, P.REPS, []); end
    R.accWid = decode_pp(Xs, condWid, allU, P, P.REPS, []);
    R.preAtt = mean(R.accAtt(tC < 0, :), 1);                             % should be ~0.5
    % cross-width generalisation (late-window mean, centred per width)
    Xl = cell(nU, 1);
    for u = 1:nU
        v = mean(Xd{u}(:, late), 2);  wid = meta(Ua(u).stim, 3);
        for c = 1:3, v(wid == c) = v(wid == c) - mean(v(wid == c)); end
        Xl{u} = v;
    end
    G = nan(3, 3);
    for a = 1:3
        for bw = 1:3
            if a == bw
                G(a, bw) = decode_pp(Xl, condAtt(:, a), allU, P, P.REPS, []);
            else
                G(a, bw) = decode_pp(Xl, condAtt(:, a), allU, P, P.REPS, condAtt(:, bw));
            end
        end
    end
    R.genAtt = G;
    % permutation null
    nullAtt = nan(P.NPERM, numel(tC));  nullWid = nan(P.NPERM, numel(tC));
    for pI = 1:P.NPERM
        cp = cellfun(@perm_cond, condAtt(:, 3), 'UniformOutput', false);
        nullAtt(pI, :) = decode_pp(Xs, cp, allU, P, 1, []);
        cw = cellfun(@perm_cond, condWid, 'UniformOutput', false);
        nullWid(pI, :) = decode_pp(Xs, cw, allU, P, 1, []);
    end
    post = tC > 0;
    R.chanceAtt = prctile(max(nullAtt(:, post), [], 2), 95);
    R.chanceWid = prctile(max(nullWid(:, post), [], 2), 95);
    R.nullAttMean = mean(nullAtt, 1)';  R.nullWidMean = mean(nullWid, 1)';
    for c = 1:3, R.sigAtt(:, c) = runs_min(R.accAtt(:, c) > R.chanceAtt & post, 3); end
    R.sigWid = runs_min(R.accWid > R.chanceWid & post, 3);
    % decoding latencies + site bootstrap
    R.halfDec = arrayfun(@(c) halfrise(tC, R.accAtt(:, c), 0.5, P.LATE, P.HOLD), (1:3)');
    R.latDec  = arrayfun(@(c) fit_sigmoid(tC, R.accAtt(:, c), 0.5), (1:3)');
    R.halfWid = halfrise(tC, R.accWid, 1/3, [100 200], P.HOLD);
    R.accAttBoot = nan(P.NBOOT, numel(tC), 3);
    hd = nan(P.NBOOT, 3);  ld = nan(P.NBOOT, 3);  hw = nan(P.NBOOT, 1);
    for b = 1:P.NBOOT
        sb = randi(nSite, nSite, 1);
        ub = cell2mat(arrayfun(@(s) find(siteIdx == s)', sb', 'UniformOutput', false));
        for c = 1:3
            accB = decode_pp(Xs, condAtt(:, c), ub, P, P.BOOT_REPS, []);
            R.accAttBoot(b, :, c) = accB;
            hd(b, c) = halfrise(tC, accB, 0.5, P.LATE, P.HOLD);
            ld(b, c) = fit_sigmoid(tC, accB, 0.5);
        end
        hw(b) = halfrise(tC, decode_pp(Xs, condWid, ub, P, 1, []), 1/3, [100 200], P.HOLD);
    end
    R.halfDecB = hd;  R.halfDecCI = prctile(hd, [2.5 97.5])';
    R.p_halfDec = [boot_p(hd(:,1) - hd(:,3)), boot_p(hd(:,1) - hd(:,2)), boot_p(hd(:,2) - hd(:,3))];
    R.latDecCI = prctile(ld, [2.5 97.5])';
    R.p_latDec = [boot_p(ld(:,1) - ld(:,3)), boot_p(ld(:,1) - ld(:,2)), boot_p(ld(:,2) - ld(:,3))];
    R.halfWidCI = prctile(hw, [2.5 97.5]);
    R.distDeg = [Ua.distDeg];  R.fam = [Ua.fam];  R.ch = [Ua.ch];  R.unitIdx = sel;
    if isfield(Ua, 'arr'), R.arr = [Ua.arr]; end
    R.halfRule = sprintf('50%% of 300-500 ms mean, held >= %d ms', P.HOLD * 10);

    fprintf(['[%s %s] pre-stim A-D %s, pre-stim decoding %s\n' ...
             '   A-D half-rise %s CI %s/%s P(1v3)=%.3f | sigmoid %s P(1v3)=%.3f\n' ...
             '   decoding half-rise %s CI %s/%s P(1v3)=%.3f | sigmoid %s P(1v3)=%.3f | width %.0f ms\n' ...
             '   late A-D %s P31=%.2g | vis %s P31=%.2g | gen %s\n'], MONKEY, R.area, ...
        mat2str(mean(R.preAD), 2), mat2str(R.preAtt, 2), ...
        mat2str(R.halfAD'), mat2str(R.halfADCI(:,1)'), mat2str(R.halfADCI(:,2)'), R.p_halfAD(1), mat2str(round(R.latAD')), R.p_latAD(1), ...
        mat2str(R.halfDec'), mat2str(R.halfDecCI(:,1)'), mat2str(R.halfDecCI(:,2)'), R.p_halfDec(1), mat2str(round(R.latDec')), R.p_latDec(1), R.halfWid, ...
        mat2str(mean(R.lateAD), 3), R.p_lateAD_31, mat2str(mean(R.visResp), 3), R.p_vis_31, mat2str(G, 2));
    RES(ai).R = R;
end
save(fullfile(outDir, ['region_results' sfx '.mat']), 'RES', 'P', 'tC', 'MONKEY', 'UNIT_MODE');
fprintf('[%s] saved region_results.mat\n', MONKEY);

% =============================================================================
function m = cell_mean(x, mk, day, c, attCode)
% Mean trace over stimuli of width c with col4 == attCode: per stimulus the mean
% of its per-day means (equal day weights), then the mean over stimuli.
rows = find(mk(:,3) == c & mk(:,4) == attCode);
keys = unique(mk(rows, [5 8]), 'rows');          % cue position x colour = one stimulus
ms = nan(size(keys, 1), size(x, 2));
for k = 1:size(keys, 1)
    r = rows(mk(rows,5) == keys(k,1) & mk(rows,8) == keys(k,2));
    dd = unique(day(r));
    md = nan(numel(dd), size(x, 2));
    for j = 1:numel(dd), md(j, :) = mean(x(r(day(r) == dd(j)), :), 1); end
    ms(k, :) = mean(md, 1);
end
m = mean(ms, 1);
end

function cond = make_cond(mk, day, classFun, nCls, keys)
% cond.idx{cl, k, d}: trial indices of class cl, condition k, day d.
% Conditions: rows of keys = [cue position, colour] (attention) or
% [label, cue position, colour] (width). cond.vd{k}: days with trials in every class.
nDay = max(day);  nK = numel(keys);
cond.idx = cell(nCls, nK, nDay);
for cl = 1:nCls
    base = classFun(mk, cl);
    for k = 1:nK
        key = keys{k};
        if numel(key) == 2
            m = base & mk(:,5) == key(1) & mk(:,8) == key(2);
        else
            m = base & mk(:,4) == key(1) & mk(:,5) == key(2) & mk(:,8) == key(3);
        end
        for d = 1:nDay, cond.idx{cl, k, d} = find(m & day == d); end
    end
end
cond.vd = cell(1, nK);
for k = 1:nK
    ok = true(1, nDay);
    for cl = 1:nCls, ok = ok & ~cellfun(@isempty, squeeze(cond.idx(cl, k, :)))'; end
    cond.vd{k} = find(ok);
end
end

function acc = decode_pp(Xs, cond, units, P, reps, condTest)
% Pseudo-population decoding, diagonal LDA. Every pseudo-trial of condition k
% takes, for each unit independently, a random valid day and a random trial
% of that class/condition/day (so both classes sample all days equally).
% condTest empty: K-fold CV within cond. Otherwise train on all trials of cond
% and test on trials of condTest (cross-condition generalisation).
nB = size(Xs{units(1)}, 2);
nCls = size(cond{units(1)}.idx, 1);  nK = size(cond{units(1)}.idx, 2);
nU = numel(units);  cross = ~isempty(condTest);
accR = zeros(reps, nB);
for r = 1:reps
    fold = cell(nU, 1);
    if ~cross
        for i = 1:nU
            id = cond{units(i)}.idx;  f = cell(size(id));
            for q = 1:numel(id), f{q} = mod(randperm(numel(id{q})), P.K) + 1; end
            fold{i} = f;
        end
    end
    correct = zeros(1, nB);  total = 0;
    for kf = 1:P.K
        nTr = nCls * nK * P.NPT_TRAIN;  nTe = nCls * nK * P.NPT_TEST;
        Xtr = zeros(nTr, nU, nB);  Xte = zeros(nTe, nU, nB);
        ytr = repelem((1:nCls)', nK * P.NPT_TRAIN);  yte = repelem((1:nCls)', nK * P.NPT_TEST);
        for i = 1:nU
            cu = cond{units(i)};  X = Xs{units(i)};
            if cross, ct = condTest{units(i)}; end
            rTr = 0;  rTe = 0;
            for cl = 1:nCls
                for k = 1:nK
                    vd = cu.vd{k};
                    if cross, vdT = ct.vd{k}; else, vdT = vd; end
                    if isempty(vd) || isempty(vdT)
                        rTr = rTr + P.NPT_TRAIN;  rTe = rTe + P.NPT_TEST;  continue;   % stays 0 for this unit
                    end
                    dTr = reshape(vd(randi(numel(vd), P.NPT_TRAIN, 1)), [], 1);
                    dTe = reshape(vdT(randi(numel(vdT), P.NPT_TEST, 1)), [], 1);
                    rowsTr = zeros(P.NPT_TRAIN, 1);
                    for d = unique(dTr(:))'
                        sd = dTr == d;  id = cu.idx{cl, k, d};
                        if cross, pool = id;
                        else, ff = fold{i}{cl, k, d};  pool = id(ff ~= kf);
                        end
                        if ~isempty(pool), rowsTr(sd) = pool(randi(numel(pool), nnz(sd), 1)); end
                    end
                    rowsTe = zeros(P.NPT_TEST, 1);
                    for d = unique(dTe(:))'
                        sd = dTe == d;
                        if cross, pool = ct.idx{cl, k, d};
                        else, id = cu.idx{cl, k, d};  ff = fold{i}{cl, k, d};  pool = id(ff == kf);
                        end
                        if ~isempty(pool), rowsTe(sd) = pool(randi(numel(pool), nnz(sd), 1)); end
                    end
                    okR = rowsTr > 0;  Xtr(rTr + find(okR), i, :) = X(rowsTr(okR), :);   % no test trial is ever used for training
                    okR = rowsTe > 0;  Xte(rTe + find(okR), i, :) = X(rowsTe(okR), :);
                    rTr = rTr + P.NPT_TRAIN;  rTe = rTe + P.NPT_TEST;
                end
            end
        end
        pred = dlda(Xtr, ytr, Xte, nCls);
        correct = correct + sum(pred == yte, 1);
        total = total + nTe;
    end
    accR(r, :) = correct / total;
end
acc = mean(accR, 1)';
end

function pred = dlda(Xtr, ytr, Xte, nCls)
% Diagonal LDA per time bin. X: [trials x units x bins]. pred: [test x bins]
[nTe, nUn, nB] = size(Xte);
mu = zeros(nCls, nUn, nB);  v = zeros(1, nUn, nB);
for cl = 1:nCls
    Xc = Xtr(ytr == cl, :, :);
    mu(cl, :, :) = mean(Xc, 1);
    v = v + sum((Xc - mean(Xc, 1)).^2, 1);
end
v = v / (size(Xtr, 1) - nCls) + 1e-6;
d = zeros(nTe, nCls, nB);
for cl = 1:nCls, d(:, cl, :) = sum((Xte - mu(cl, :, :)).^2 ./ v, 2); end
[~, pred] = min(d, [], 2);
pred = reshape(pred, nTe, nB);
end

function c = perm_cond(c)
% Shuffle class labels within each condition x day cell (counts kept).
for k = 1:size(c.idx, 2)
    for d = 1:size(c.idx, 3)
        n = cellfun(@numel, c.idx(:, k, d));
        if sum(n) == 0, continue; end
        pool = vertcat(c.idx{:, k, d});  pool = pool(randperm(numel(pool)));
        e = [0; cumsum(n)];
        for cl = 1:numel(n), c.idx{cl, k, d} = pool(e(cl)+1:e(cl+1)); end
    end
end
end

function lat = halfrise(t, y, base, lateWin, hold)
% First time >= 0 ms at which the 30-ms-smoothed curve reaches 50% of its
% late-window mean (above base; pre-stimulus mean when base == 0) and stays
% there for 'hold' bins.
y = movmean(double(y(:)), 3);  t = double(t(:));
if base == 0, y = y - mean(y(t < 0)); else, y = y - base; end
lv = mean(y(t > lateWin(1) & t < lateWin(2)));
lat = NaN;
if ~(lv > 0), return; end
above = (y >= lv / 2) & t >= 0;
run = movsum(above, [0 hold - 1]) == hold;
k = find(run, 1);
if ~isempty(k), lat = t(k); end
end

function lat = fit_sigmoid(t, y, base)
y = double(y(:));  t = double(t(:));
if base == 0, y = y - mean(y(t < 0)); else, y = y - base; end
m = t >= 0 & t <= 500;  yy = y(m);  tt = t(m);
f = @(q, x) q(1) ./ (1 + exp(-(x - q(2)) / q(3)));
A0 = max(max(yy), 0.01);  k = find(yy > A0/2, 1);
if isempty(k), t00 = 250; else, t00 = tt(k); end
lat = NaN;
try
    [q, ssr] = lsqcurvefit(f, [A0 t00 30], tt, yy, [0 0 5], [3 500 150], optimset('Display', 'off'));
    if 1 - ssr / sum((yy - mean(yy)).^2) >= 0.4 && q(1) > 0, lat = q(2); end
catch
end
end

function s = runs_min(mask, n)
mask = mask(:)';  s = false(size(mask));
d = diff([0 mask 0]);  on = find(d == 1);  off = find(d == -1) - 1;
for k = 1:numel(on), if off(k) - on(k) + 1 >= n, s(on(k):off(k)) = true; end, end
s = s(:);
end

function p = boot_p(d)
d = d(isfinite(d));
if isempty(d), p = NaN; return; end
p = max(min(1, 2 * min(mean(d <= 0), mean(d >= 0))), 1 / numel(d));
end

function sig = cluster_signflip(d, tC, nPerm)
% d: units x bins (A - D). One-sided cluster test (A > D) over 0-500 ms;
% cluster P < 0.01, >= 3 bins (30 ms).
post = tC(:)' > 0;
dd = d(:, post);  dd = dd(all(isfinite(dd), 2), :);  n = size(dd, 1);
tcrit = tinv(0.95, n - 1);
tstat = @(x) mean(x, 1) ./ (std(x, 0, 1) / sqrt(n));
[cl, mass] = clusters(tstat(dd), tcrit);
mx = zeros(nPerm, 1);
for k = 1:nPerm
    [~, m] = clusters(tstat(dd .* sign(rand(n, 1) - 0.5)), tcrit);
    if ~isempty(m), mx(k) = max(m); end
end
s = false(1, size(dd, 2));
for c = 1:size(cl, 1)
    pc = (1 + sum(mx >= mass(c))) / (1 + nPerm);
    if pc < 0.01 && cl(c,2) - cl(c,1) + 1 >= 3, s(cl(c,1):cl(c,2)) = true; end
end
sig = false(numel(tC), 1);  sig(post) = s;
end

function [cl, mass] = clusters(t, tcrit)
a = [false, t > tcrit, false];  d = diff(a);
st = find(d == 1);  en = find(d == -1) - 1;
cl = [st(:) en(:)];  mass = arrayfun(@(k) sum(t(st(k):en(k))), 1:numel(st))';
end
