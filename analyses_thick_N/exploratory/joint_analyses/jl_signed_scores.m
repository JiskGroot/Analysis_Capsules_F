function [sc, se] = jl_signed_scores(Xc, Xe, stimC, stimE, img, role, aSite, nStim)
% JL_SIGNED_SCORES  Per-trial signed T-D score (trials x bins) for correct
% trials (leave-one-out stimulus means) and, optionally, for other trials Xe
% scored against the correct-trial image means.
%   score = mean over sites u with aSite(u,img) ~= 0 of
%           aSite(u,img) * role(stim) * (x_u - m_u,img),
%   m_u,img = (mean of role+ stimulus means + mean of role- stimulus means) / 2.
[nU, nTrC, nB] = size(Xc);
Ssum = zeros(nU, nB, nStim);  Scnt = zeros(nU, nB, nStim);
for k = 1:nStim
    xk = Xc(:, stimC == k, :);
    Ssum(:, :, k) = squeeze(sum(xk, 2, 'omitnan'));
    Scnt(:, :, k) = squeeze(sum(~isnan(xk), 2));
end
Mk = Ssum ./ Scnt;
nImg = size(aSite, 2);
imgMean = @(Mx, q) (mean(Mx(:, :, img == q & role > 0), 3, 'omitnan') + ...
                    mean(Mx(:, :, img == q & role < 0), 3, 'omitnan')) / 2;
mImg = nan(nU, nB, nImg);
for q = 1:nImg, mImg(:, :, q) = imgMean(Mk, q); end

sc = nan(nTrC, nB);
for t = 1:nTrC
    k = stimC(t);  q = img(k);  w = aSite(:, q) * role(k);  u = w ~= 0;
    if ~any(u), continue; end
    x = reshape(Xc(u, t, :), sum(u), nB);
    % leave-one-out: remove this trial from its stimulus mean
    Mloo = Mk(u, :, :);
    ok = ~isnan(x);
    nk = Scnt(u, :, k) - ok;
    xz = x;  xz(~ok) = 0;
    mk = (Ssum(u, :, k) - xz) ./ nk;  mk(nk == 0) = NaN;
    Mloo(:, :, k) = mk;
    kp = img == q & role > 0;  km = img == q & role < 0;
    m = (mean(Mloo(:, :, kp), 3, 'omitnan') + mean(Mloo(:, :, km), 3, 'omitnan')) / 2;
    sc(t, :) = mean((x - m) .* w(u), 1, 'omitnan');
end

se = [];
if nargin >= 2 && ~isempty(Xe)
    nTrE = size(Xe, 2);  se = nan(nTrE, nB);
    for t = 1:nTrE
        k = stimE(t);  q = img(k);  w = aSite(:, q) * role(k);  u = w ~= 0;
        if ~any(u), continue; end
        x = reshape(Xe(u, t, :), sum(u), nB);
        se(t, :) = mean((x - mImg(u, :, q)) .* w(u), 1, 'omitnan');
    end
end
end
