% en_onset_base0.m
% Robustness check for the Fig_width_main onsets: the shared-slope logistic of en_insample.m
% (y = a + b / (1 + exp(-(t - t0) / tau)), a and b per width, tau shared) refitted with the
% baseline a FIXED at 0 (y = b / (1 + exp(-(t - t0) / tau))). Same image-level decoder output
% (en_insample_<M>_snr<thr>.mat: imgMean / imgTier / imgN), fit window, validity limits,
% image bootstrap (1000) and width-label permutation (1000) as en_insample.m.
% Output: results_thick/elastic_net_decoder/en_onset_base0.txt (+ .mat)
capsRoot = 'C:/Users/groot2/Documents/belangrijk/2026/Capsules';
files = {fullfile(capsRoot, 'results_thick', 'elastic_net_decoder', 'en_insample_N_snr0.7.mat'), ...
         fullfile(capsRoot, 'results_thick_F', 'elastic_net_decoder', 'en_insample_F_snr0.1.mat')};
areas = {'V1', 'V4', 'IT'};  NBOOT = 1000;  NPERM = 1000;  FITW = [-100 500];
rng(20261023, 'twister');
R = struct();  lines = {};
for m = 1:2
    O = load(files{m}).OUT;  tC = O.tC(:);  M = O.monkey;
    for ai = 1:3
        A = O.(areas{ai});
        if ~isfield(A, 'imgMean'), continue; end
        Y = A.curve;  F0 = A.fit.shared;
        [t0, prm] = fit0(tC, Y, FITW, F0.t0);
        bt = nan(NBOOT, 3);
        for kb = 1:NBOOT
            Yb = zeros(size(Y));
            for t = 1:3
                idx = find(A.imgTier == t);  pick = idx(randi(numel(idx), numel(idx), 1));
                Yb(:, t) = wmean(A.imgMean(pick, :), A.imgN(pick));
            end
            bt(kb, :) = fit0(tC, Yb, FITW, t0);
        end
        use = find(A.imgTier == 1 | A.imgTier == 3);  lab0 = A.imgTier(use);  nul = nan(NPERM, 1);
        for kp = 1:NPERM
            lab = lab0(randperm(numel(lab0)));  Yp = Y;
            Yp(:, 1) = wmean(A.imgMean(use(lab == 1), :), A.imgN(use(lab == 1)));
            Yp(:, 3) = wmean(A.imgMean(use(lab == 3), :), A.imgN(use(lab == 3)));
            tp = fit0(tC, Yp, FITW, t0);  nul(kp) = tp(1) - tp(3);
        end
        d = t0(1) - t0(3);  nl = nul(isfinite(nul));
        p = (1 + nnz(abs(nl) >= abs(d))) / (1 + numel(nl));
        ci = prctile(bt, [2.5 97.5]);  dci = prctile(bt(:, 1) - bt(:, 3), [2.5 97.5]);
        R.(M).(areas{ai}) = struct('t0', t0, 'tau', prm(1, 3), 'amp', prm(:, 1)', 'ci', ci, 'diff', d, 'diffCI', dci, 'p', p, ...
            'fail', mean(isnan(bt), 1), 't0free', F0.t0, 'diffFree', F0.diff, 'pFree', F0.pPerm);
        lines{end + 1} = sprintf(['%s %s | baseline fixed 0: t0 %3.0f / %3.0f / %3.0f ms (tau %2.0f), thin-thick %+4.0f [%4.0f, %4.0f], P %.3f, fit fail %s' ...
            ' | free baseline (figure): t0 %3.0f / %3.0f / %3.0f, thin-thick %+4.0f, P %.3f'], M, areas{ai}, t0, prm(1, 3), d, dci, p, ...
            mat2str(mean(isnan(bt), 1), 2), F0.t0, F0.diff, F0.pPerm); %#ok<SAGROW>
        fprintf('%s\n', lines{end});
    end
end
outDir = fullfile(capsRoot, 'results_thick', 'elastic_net_decoder');
fid = fopen(fullfile(outDir, 'en_onset_base0.txt'), 'w');
fprintf(fid, 'Shared-slope logistic onsets with the baseline fixed at 0 (en_onset_base0.m, %s)\n', datestr(now, 'yyyy-mm-dd'));
fprintf(fid, 'Image bootstrap %d, width-label permutation %d; fit window %d..%d ms; same decoder output as Fig_width_main.\n\n', NBOOT, NPERM, FITW);
fprintf(fid, '%s\n', lines{:});  fclose(fid);
save(fullfile(outDir, 'en_onset_base0.mat'), 'R');

function [t0, prm] = fit0(t, Y, w, start)
% shared tau, baseline 0: y = b * g(t - t0); b linear, t0 (per width) and log(tau) searched
t = double(t(:));  use = t >= w(1) & t <= w(2);  t = t(use);  Y = double(Y(use, :));  nW = size(Y, 2);
if nargin < 4 || numel(start) ~= nW || any(~isfinite(start)), start = repmat(200, 1, nW); end
start = start(:)';
opt = optimset('Display', 'off', 'MaxFunEvals', 2000, 'MaxIter', 2000, 'TolX', 1e-3, 'TolFun', 1e-8);
best = Inf;
for sh = [0 -40 40]
    q = fminsearch(@(q) sse(q, t, Y), [start + sh, log(20)], opt);  e = sse(q, t, Y);
    if e < best, best = e; qb = q; end
end
[~, b] = sse(qb, t, Y);
prm = [b(:) qb(1:nW)' repmat(exp(qb(end)), nW, 1)];         % amplitude, t0, tau
t0 = nan(1, nW);
for k = 1:nW
    if prm(k, 1) > 0 && prm(k, 2) > 0 && prm(k, 2) < 450 && prm(k, 3) > 3 && prm(k, 3) < 150, t0(k) = prm(k, 2); end
end
end

function [e, b] = sse(q, t, Y)
nW = size(Y, 2);  e = 0;  b = zeros(1, nW);
for k = 1:nW
    g = 1 ./ (1 + exp(-(t - q(k)) / exp(q(end))));
    b(k) = (g' * Y(:, k)) / (g' * g);  e = e + sum((Y(:, k) - b(k) * g) .^ 2);
end
end

function m = wmean(A, n), m = (sum(A .* n(:), 1) / sum(n))'; end
