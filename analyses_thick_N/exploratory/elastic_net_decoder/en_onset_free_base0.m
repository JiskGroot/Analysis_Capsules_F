% en_onset_free_base0.m
% Onsets for Fig_width_main with the model chosen on 2026-10-23: per width a logistic with
% its OWN steepness and the baseline FIXED at 0,
%     y(t) = amplitude / (1 + exp(-(t - t0) / tau)),     amplitude, t0, tau per width,
% fitted from -100 to 500 ms to the image-mean decoder output of en_insample.m (in-sample
% elastic net; files en_insample_N_snr0.7.mat / en_insample_F_snr0.1.mat).
% A fit counts when amplitude > 0, 0 < t0 < 450 ms and 3 < tau < 150 ms (as en_insample.m).
% 95% CI: image bootstrap (1000, images resampled within width); thin vs thick: width labels
% permuted between thin and thick images (1000), two-sided.
% Output: results_thick/elastic_net_decoder/en_onsets_free_base0.mat (R.<monkey>.<area>) + .txt
capsRoot = 'C:/Users/groot2/Documents/belangrijk/2026/Capsules';
files = {fullfile(capsRoot, 'results_thick', 'elastic_net_decoder', 'en_insample_N_snr0.7.mat'), ...
         fullfile(capsRoot, 'results_thick_F', 'elastic_net_decoder', 'en_insample_F_snr0.1.mat')};
areas = {'V1', 'V4', 'IT'};  NBOOT = 1000;  NPERM = 1000;  FITW = [-100 500];
if ~exist('TAU_MAX', 'var'), TAU_MAX = 150; end                 % validity limit for tau (ms)
sfx = '';  if TAU_MAX ~= 150, sfx = sprintf('_tau%d', TAU_MAX); end
rng(20261023, 'twister');
R = struct();  lines = {};
for m = 1:2
    O = load(files{m}).OUT;  tC = O.tC(:);  M = O.monkey;
    for ai = 1:3
        A = O.(areas{ai});  Y = A.curve;
        [t0, prm] = fitfree0(tC, Y, FITW, A.fit.shared.t0, TAU_MAX);
        bt = nan(NBOOT, 3);  btau = bt;
        for kb = 1:NBOOT
            Yb = zeros(size(Y));
            for t = 1:3
                idx = find(A.imgTier == t);  pick = idx(randi(numel(idx), numel(idx), 1));
                Yb(:, t) = wmean(A.imgMean(pick, :), A.imgN(pick));
            end
            [bt(kb, :), pb] = fitfree0(tC, Yb, FITW, t0, TAU_MAX);  btau(kb, :) = pb(:, 3)';
        end
        use = find(A.imgTier == 1 | A.imgTier == 3);  lab0 = A.imgTier(use);  nul = nan(NPERM, 1);
        for kp = 1:NPERM
            lab = lab0(randperm(numel(lab0)));  Yp = Y;
            Yp(:, 1) = wmean(A.imgMean(use(lab == 1), :), A.imgN(use(lab == 1)));
            Yp(:, 3) = wmean(A.imgMean(use(lab == 3), :), A.imgN(use(lab == 3)));
            tp = fitfree0(tC, Yp, FITW, t0, TAU_MAX);  nul(kp) = tp(1) - tp(3);
        end
        d = t0(1) - t0(3);  nl = nul(isfinite(nul));
        p = NaN;  if isfinite(d) && ~isempty(nl), p = (1 + nnz(abs(nl) >= abs(d))) / (1 + numel(nl)); end
        F = struct('t0', t0, 'tau', prm(:, 3)', 'amp', prm(:, 1)', 'params', [zeros(3, 1) prm(:, 1) prm(:, 2) prm(:, 3)], ...
            'boot', bt, 'ci', prctile(bt, [2.5 97.5]), 'tauCI', prctile(btau, [2.5 97.5]), 'diff', d, ...
            'diffCI', prctile(bt(:, 1) - bt(:, 3), [2.5 97.5]), 'pPerm', p, 'fitFail', mean(isnan(bt), 1), 'model', 'free tau, baseline 0');
        R.(M).(areas{ai}) = F;
        S0 = A.fit.shared;
        lines{end + 1} = sprintf(['%s %s | free tau, base 0: t0 %3.0f / %3.0f / %3.0f ms, tau %2.0f / %2.0f / %2.0f, thin-thick %+4.0f [%4.0f, %4.0f], P %.3f, fail %s' ...
            ' | figure until now (shared tau, free base): %3.0f / %3.0f / %3.0f, %+4.0f, P %.3f'], M, areas{ai}, t0, F.tau, d, F.diffCI, p, ...
            mat2str(F.fitFail, 2), S0.t0, S0.diff, S0.pPerm); %#ok<SAGROW>
        fprintf('%s\n', lines{end});
    end
end
outDir = fullfile(capsRoot, 'results_thick', 'elastic_net_decoder');
save(fullfile(outDir, ['en_onsets_free_base0' sfx '.mat']), 'R', 'NBOOT', 'NPERM', 'FITW', 'TAU_MAX');
fid = fopen(fullfile(outDir, ['en_onsets_free_base0' sfx '.txt']), 'w');
fprintf(fid, 'Onsets: logistic per width with its own steepness, baseline fixed at 0, valid if tau < %d ms (en_onset_free_base0.m, %s)\n\n', TAU_MAX, datestr(now, 'yyyy-mm-dd'));
fprintf(fid, '%s\n', lines{:});  fclose(fid);

function [t0, prm] = fitfree0(t, Y, w, start, tauMax)
% per width: y = b * g(t; t0, tau); b linear, t0 and log(tau) searched from several starts
t = double(t(:));  use = t >= w(1) & t <= w(2);  t = t(use);  Y = double(Y(use, :));  nW = size(Y, 2);
if nargin < 4 || numel(start) ~= nW, start = repmat(200, 1, nW); end
opt = optimset('Display', 'off', 'MaxFunEvals', 2000, 'MaxIter', 2000, 'TolX', 1e-3, 'TolFun', 1e-8);
t0 = nan(1, nW);  prm = nan(nW, 3);                                   % amplitude, t0, tau
for k = 1:nW
    best = Inf;  s0s = [150 250];  if isfinite(start(k)), s0s = [start(k) s0s]; end
    for s0 = s0s
        for lt = log([20 50])
            q = fminsearch(@(q) sse(q, t, Y(:, k)), [s0 lt], opt);  e = sse(q, t, Y(:, k));
            if e < best, best = e; qb = q; end
        end
    end
    [~, b] = sse(qb, t, Y(:, k));  prm(k, :) = [b qb(1) exp(qb(2))];
    if b > 0 && qb(1) > 0 && qb(1) < 450 && exp(qb(2)) > 3 && exp(qb(2)) < tauMax, t0(k) = qb(1); end
end
end

function [e, b] = sse(q, t, y)
g = 1 ./ (1 + exp(-(t - q(1)) / exp(q(2))));  b = (g' * y) / (g' * g);  e = sum((y - b * g) .^ 2);
end

function m = wmean(A, n), m = (sum(A .* n(:), 1) / sum(n))'; end
