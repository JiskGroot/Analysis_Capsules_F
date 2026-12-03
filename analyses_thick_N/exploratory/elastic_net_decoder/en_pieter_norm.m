function [spont, scale] = en_pieter_norm(cfg, MONKEY, nCh)
% Per-channel normalisation constants as in Pieter's attention decoders
% (Attention_decoding_V1_proof.m): normalised = (normMUA - muSpont) / (top - muSpont),
% top = the largest mean response over colour x early/late window.
% Same SNR source and channel mapping as sd_compute.m.
areaNames = {'V1', 'V4', 'IT'};
areaCh = {cfg.chanV1(:), cfg.chanV4(:), cfg.chanIT(:)};
spont = nan(nCh, 1);  scale = nan(nCh, 1);
S3 = load(fullfile(cfg.matDir, sprintf('SNR_capsules_%s_thick.mat', MONKEY)), 'R');
for ai = 1:3
    Sgeo = load(fullfile(cfg.matDir, sprintf('Tall_%s_thick_%s.mat', areaNames{ai}, MONKEY)));
    Tall = Sgeo.(['Tall_' areaNames{ai}]);
    if ai == 1, rows = cfg.chanV1(:); else, rows = Sgeo.RFrange(:); end
    assert(isequal(sort(rows), sort(areaCh{ai})), 'Tall rows do not match the %s channels.', areaNames{ai});
    R3 = S3.R;
    R3.meanAct = R3.meanAct(rows, :, :);  R3.meanSqAct = R3.meanSqAct(rows, :, :);
    if ismatrix(R3.nTrials) && size(R3.nTrials, 1) >= max(rows), R3.nTrials = R3.nTrials(rows, :); end
    sr = (1:numel(rows))';
    SN = compute_snr_per_color_sites(R3, Tall, sr, 'Verbose', false);
    top = max([SN.muYellowEarly(sr), SN.muYellowLate(sr), SN.muPurpleEarly(sr), SN.muPurpleLate(sr)], [], 2);
    spont(rows) = double(SN.muSpont(sr));
    scale(rows) = double(top) - double(SN.muSpont(sr));
end
scale(~isfinite(scale) | scale <= 0) = NaN;
end
