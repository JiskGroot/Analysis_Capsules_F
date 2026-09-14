function td = td_timecourse_thick(meanAct, isTarget, isDistractor, scale, stimMask)
%TD_TIMECOURSE_THICK  Vectorized T-D time course for one thickness/cone group.
%
%  meanAct      [nSites x nStim x nBins]  pre-loaded double
%  isTarget     [nSites x nStim] logical
%  isDistractor [nSites x nStim] logical
%  scale        [nSites x 1]  muTop - muSpont per site
%  stimMask     [nStim x 1]  logical — which stimuli belong to this group
%
%  Returns td   [nSites x nBins]  (T-D)/scale; NaN for invalid sites.

stimMask = stimMask(:)';            % row vector [1 x nStim]
[nSites, ~, nBins] = size(meanAct);
td = nan(nSites, nBins);

for s = 1:nSites
    if ~isfinite(scale(s)) || scale(s) <= 0, continue; end
    T_stims = isTarget(s,:) & stimMask;
    D_stims = isDistractor(s,:) & stimMask;
    if ~any(T_stims) || ~any(D_stims), continue; end
    muT = squeeze(mean(meanAct(s, T_stims, :), 2));  % [nBins x 1]
    muD = squeeze(mean(meanAct(s, D_stims, :), 2));
    td(s,:) = (muT(:)' - muD(:)') / scale(s);
end
end
