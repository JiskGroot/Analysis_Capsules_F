% width_resp_cache.m
% V1 attended / distractor responses for Fig_width_main (panels b, c, f, g), both
% monkeys. Inclusion as the '_rfov' cache (day-balanced responses, >= 1 deg from the other
% arm, junction overlap excluded, sites with pairs at all three widths), with the unified
% settings in SEL below. The modulation criterion is pooled over widths, so it cannot favour a width.
% Output: results_thick/main_width_figure/width_resp_cache.mat (RESP.N, RESP.F, SEL)

capsRoot = 'C:/Users/groot2/Documents/belangrijk/2026/Capsules';
% Unified pipeline (2026-10-21; both monkeys, response panels and decoder alike):
%   peak normalization (normMUA already has one baseline per channel x day, norm_MUA.m),
%   no extra pre-stimulus correction (no systematic pre-stimulus A - D at the image level in
%   any area or monkey; a per-stimulus baseline from 10-24 trials only adds noise),
%   RF margin 0.5 deg, modulated sites = one-sided A > D at 300-500 ms (trial-level,
%   colour-balanced, pooled over widths) with P < 0.2 in both monkeys (P < 0.05 leaves only
%   ~7 F V1 sites; N is near-identical at either threshold). SNR: N >= 0.7, F >= 0.1 (= decoder).
common = struct('RF_MARGIN_DEG', 0.5, 'RESP_SEL', 'sig', 'pThresh', 0.2, 'NORM', 'peak', 'STIM_BASE', false, 'SEL_BASE', false);
SEL.N = common;  SEL.N.SNR_THR = 0.7;
SEL.F = common;  SEL.F.SNR_THR = 0.1;
RESP = struct();
for M = 'NF'
    if M == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
    P = struct('MONKEY', M, 'N_GC', 2, 'MIN_ALONG_PX', 0, 'MIN_GAP_PX', round(cfg.pixPerDeg), ...
        'EXCLUDE_OVERLAP', true, 'FIT_TRANGE', [-200 500], 'MIN_PAIRS', 20, 'MIN_R2', 0.4, 'MIN_BOOT_OK', 0.5, ...
        'MIN_SITES', 5, 'SITE_SEL', 'sig', 'ONE_SIDED', true, 'N_BOOT', 10, 'SEED', 1, 'DO_RESP', true, ...
        'CLUSTER_P', 0.05, 'CLUSTER_ALPHA', 0.01, 'N_PERM', 2000, 'MIN_CLUSTER_BINS', 3, 'MIN_EFFECT', 0.02, ...
        'RESP_SUFFIX', '_daybal', 'WITHIN_SITE', true, 'RF_MARGIN_DEG', 0.25, 'FALLBACK_ALL', false);
    f = fieldnames(SEL.(M));  for k = 1:numel(f), P.(f{k}) = SEL.(M).(f{k}); end
    D = compute_tier_along('V1', P);
    RESP.(M) = struct('tC', D.tC, 'resp', D.resp, 'tierWidthDeg', D.tierWidthDeg, 'nSitesSNR', D.nSitesSNR, ...
        'nSitesSig', D.nSitesSig, 'P', P, 'ppd', D.ppd, 'armLenDeg', D.armLenDeg, 'armAngleDeg', D.armAngleDeg, ...
        'tierWidthPxMid', D.tierWidthPxMid);    % geometry for the schematic (panel a), at cfg.pixPerDeg
end
save(fullfile(capsRoot, 'results_thick', 'main_width_figure', 'width_resp_cache.mat'), 'RESP', 'SEL');
fprintf('Saved width_resp_cache.mat\n');
