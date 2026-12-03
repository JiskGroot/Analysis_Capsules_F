% err_compute.m
% Attentional modulation on error trials. Set M = 'N'/'F', DS = 'lines'/'thick2'.
%
% Per trial and area, signed score s = mean over sites (RF on one object) of
% a * role * (x - m_img), where a = +1/-1 for an RF on the canonical/other arm,
% role = +1 when the cued target is the canonical arm, and m_img is the image
% mean from CORRECT trials (average of the two role means). s > 0: activity
% favours the cued object; s < 0: activity favours the other object (the one
% the monkey chose on an error). Correct trials use leave-one-out stimulus
% means. MUA: per-trial baseline (-200..0 ms), day offsets from correct trials.
%
% Correct trials are reweighted to the error trials' stimulus distribution.
% CIs: bootstrap of trials within stimulus. Error-vs-correct P: permutation of
% labels within stimulus x day (FWE = max over 0-500 ms bins). Error vs 0:
% bootstrap CI and sign of the window means.
%
% Output: results_thick/joint_analyses/err_results_<M>_<DS>.mat

if ~exist('M', 'var'), M = 'N'; end
if ~exist('DS', 'var'), DS = 'lines'; end
if ~exist('N_BOOT', 'var'), N_BOOT = 1000; end
if ~exist('N_PERM', 'var'), N_PERM = 1000; end
EARLY_WIN = [150 250];  LATE_WIN = [300 500];
rng(11);

D = jl_load(M, DS);
E = jl_load_err(D);
SNR_THR = jl_snr_thr(M, DS);
tC = D.tC;  nB = D.nB;

%% preprocessing: baseline, day offsets from correct trials
Xc = D.X - mean(D.X(:, :, tC < 0), 3, 'omitnan');
Xe = E.X - mean(E.X(:, :, tC < 0), 3, 'omitnan');
for d = unique(D.dayTr)'
    ic = D.dayTr == d;  mu = mean(Xc(:, ic, :), 2, 'omitnan');
    Xc(:, ic, :) = Xc(:, ic, :) - mu;
    ie = E.day == d;  Xe(:, ie, :) = Xe(:, ie, :) - mu;
end
if M == 'N'                                         % site x session exclusions
    EX = site_session_exclusions("N");
    for i = 1:height(EX)
        Xc(EX.siteGlobal(i), D.dayTr == EX.day(i), :) = NaN;
        Xe(EX.siteGlobal(i), E.day == EX.day(i), :) = NaN;
    end
end

stimC = D.stimTr;  stimE = E.stim;
nErrStim = accumarray(stimE, 1, [D.nStim 1]);  nCorStim = accumarray(stimC, 1, [D.nStim 1]);
wC = nErrStim(stimC) ./ nCorStim(stimC);           % reweight correct to error stimulus mix
fprintf('[%s %s] correct %d, error %d (stimuli with errors %d/%d)\n', M, DS, numel(stimC), numel(stimE), ...
    sum(nErrStim > 0), D.nStim);

inWin = @(w) tC >= w(1) & tC < w(2);
RES = struct();
for ai = 1:3
    U = find(D.chArea == ai & D.SNRch > SNR_THR & any(D.aSite ~= 0, 2));
    [sc, se] = jl_signed_scores(Xc(U, :, :), Xe(U, :, :), stimC, stimE, D.img, D.role, D.aSite(U, :), D.nStim);
    mc = wmean(sc, wC);  me = mean(se, 1, 'omitnan')';
    mcAll = mean(sc, 1, 'omitnan')';

    % bootstrap within stimulus
    bc = nan(nB, N_BOOT);  be = nan(nB, N_BOOT);
    gC = findgroups(stimC);  gE = findgroups(stimE);
    for b = 1:N_BOOT
        ic = resample_within(gC);  ie = resample_within(gE);
        bc(:, b) = wmean(sc(ic, :), wC(ic));  be(:, b) = mean(se(ie, :), 1, 'omitnan')';
    end

    % permutation: correct/error labels within stimulus x day
    allS = [sc; se];  isE = [false(size(sc, 1), 1); true(size(se, 1), 1)];
    strata = findgroups([stimC; stimE], [D.dayTr; E.day]);
    obsDiff = me - mc;  nullDiff = nan(nB, N_PERM);
    for p = 1:N_PERM
        pe = permute_within(isE, strata);
        cS = allS(~pe, :);  cStim = [stimC; stimE];  cStim = cStim(~pe);
        ne = accumarray([stimC; stimE], pe, [D.nStim 1]);  nc = accumarray(cStim, 1, [D.nStim 1]);
        w = ne(cStim) ./ nc(cStim);
        nullDiff(:, p) = mean(allS(pe, :), 1, 'omitnan')' - wmean(cS, w);
    end
    post = tC > 0 & tC < 500;
    thr = prctile(max(abs(nullDiff(post, :) - mean(nullDiff(post, :), 2)), [], 1), 95);
    sigDiff = post & abs(obsDiff - mean(nullDiff, 2)) > thr;

    win = struct();
    for wn = {'early', 'late'}
        if strcmp(wn{1}, 'early'), ii = inWin(EARLY_WIN); else, ii = inWin(LATE_WIN); end
        c = mean(mc(ii));  e = mean(me(ii));
        cb = mean(bc(ii, :), 1);  eb = mean(be(ii, :), 1);  nd = mean(nullDiff(ii, :), 1);
        win.(wn{1}) = struct('cor', c, 'corCI', prctile(cb, [2.5 97.5]), 'err', e, 'errCI', prctile(eb, [2.5 97.5]), ...
            'errP0', 2 * min(mean(eb <= 0), mean(eb >= 0)), 'ratio', e / c, 'ratioCI', prctile(eb ./ cb, [2.5 97.5]), ...
            'diffP', (1 + sum(abs(nd - mean(nd)) >= abs((e - c) - mean(nd)))) / (1 + N_PERM));
    end

    RES(ai).area = D.areaNames{ai};  RES(ai).nSites = numel(U);
    RES(ai).mc = mc;  RES(ai).me = me;  RES(ai).mcAll = mcAll;
    RES(ai).mcCI = prctile(bc, [2.5 97.5], 2);  RES(ai).meCI = prctile(be, [2.5 97.5], 2);
    RES(ai).sigDiff = sigDiff;  RES(ai).win = win;
    RES(ai).scoreErr = se;  RES(ai).scoreCor = sc;

    fprintf('[%s %s %s] %d sites\n', M, DS, D.areaNames{ai}, numel(U));
    for wn = {'early', 'late'}
        w = win.(wn{1});
        fprintf('  %-5s correct %.3f [%.3f %.3f] | error %+.3f [%+.3f %+.3f] (P vs 0 %.3f) | err/cor %.2f [%.2f %.2f] | diff P %.3f\n', ...
            wn{1}, w.cor, w.corCI, w.err, w.errCI, w.errP0, w.ratio, w.ratioCI, w.diffP);
    end
    fprintf('  FWE-sig error-correct bins: %s\n', mat2str(round(tC(sigDiff))'));
end

% thick2: errors by width tier (thin = lowest third of widths)
tierE = [];
if strcmp(DS, 'thick2')
    uw = unique(D.wImg);  tierImg = ceil(3 * arrayfun(@(w) find(uw == w), D.wImg) / numel(uw));
    tierE = tierImg(D.img(stimE));  tierC = tierImg(D.img(stimC));
    for ai = 1:3
        fprintf('[%s thick2 %s] late score by tier (correct | error, n err):', M, D.areaNames{ai});
        for t = 1:3
            fprintf('  T%d %.3f | %+.3f (%d)', t, mean(mean(RES(ai).scoreCor(tierC == t, inWin(LATE_WIN)), 2, 'omitnan'), 'omitnan'), ...
                mean(mean(RES(ai).scoreErr(tierE == t, inWin(LATE_WIN)), 2, 'omitnan'), 'omitnan'), sum(tierE == t));
        end
        fprintf('\n');
    end
end

save(fullfile(D.outDir, sprintf('err_results_%s_%s.mat', M, DS)), 'RES', 'tC', 'M', 'DS', 'SNR_THR', ...
    'EARLY_WIN', 'LATE_WIN', 'N_BOOT', 'N_PERM', 'stimE', 'tierE');
fprintf('Saved err_results_%s_%s.mat\n', M, DS);

%% ---------------------------------------------------------------------------------
function m = wmean(S, w)
ok = ~isnan(S);  S(~ok) = 0;
m = (sum(S .* w, 1) ./ sum(ok .* w, 1))';
end

function idx = resample_within(g)
n = numel(g);  [gs, ord] = sort(g(:));
first = [1; find(diff(gs)) + 1];  sz = diff([first; n + 1]);
[~, ~, gi] = unique(gs);
idx = ord(first(gi) + floor(rand(n, 1) .* sz(gi)));
end

function y = permute_within(x, strata)
y = x;
for s = unique(strata)'
    ii = find(strata == s);
    y(ii) = x(ii(randperm(numel(ii))));
end
end
