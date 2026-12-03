function W = en_rf_assign(C, marginDeg)
% RF role per channel and stimulus with the 'margin' rule of sd_compute.m and a free
% margin: +1 RF centre within marginDeg of the target arm (and nearer to it), -1 same for
% the distractor, 0 otherwise. As in sd_compute: RFs within GAP_DEG of the other arm or
% within END_DEG of an arm end / the junction are dropped. Uses the sd_cache contents.
ppd = C.ppd;  nStim = size(C.G, 1);  nCh = numel(C.xrf);
W = zeros(nCh, nStim, 'int8');
xy = [C.xrf(:) C.yrf(:)];
for k = 1:nStim
    P = [C.G(k, 1:2); C.G(k, 3:4); C.G(k, 5:6)];
    dEnd = min(pdist2(xy, P), [], 2);
    dT = C.dT(:, k);  dD = C.dD(:, k);
    ok = isfinite(dT) & isfinite(dD) & dEnd >= C.END_DEG * ppd;
    nearT = dT <= marginDeg * ppd & dD >= C.GAP_DEG * ppd & dT < dD;
    nearD = dD <= marginDeg * ppd & dT >= C.GAP_DEG * ppd & dD < dT;
    W(ok & nearT, k) = 1;
    W(ok & nearD, k) = -1;
end
end
