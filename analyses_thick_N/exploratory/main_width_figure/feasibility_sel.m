% feasibility_sel.m
% Unified pipeline check: how many V1 sites pass the per-site modulation test (one-sided
% A > D, 300-500 ms, colour-balanced, pooled widths, pre-stimulus corrected) per monkey,
% and what do the response panels look like with them? margin 0.5, z, stimulus baseline.
out = {};
for c = {{'N', 0.7}, {'F', 0.1}, {'F', 0.3}}
    M = c{1}{1};  snr = c{1}{2};
    if M == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
    P = struct('MONKEY', M, 'N_GC', 2, 'MIN_ALONG_PX', 0, 'MIN_GAP_PX', round(cfg.pixPerDeg), ...
        'EXCLUDE_OVERLAP', true, 'FIT_TRANGE', [-200 500], 'MIN_PAIRS', 20, 'MIN_R2', 0.4, 'MIN_BOOT_OK', 0.5, ...
        'MIN_SITES', 5, 'SITE_SEL', 'sig', 'ONE_SIDED', true, 'pThresh', 0.05, 'N_BOOT', 10, 'SEED', 1, 'DO_RESP', true, ...
        'CLUSTER_P', 0.05, 'CLUSTER_ALPHA', 0.01, 'N_PERM', 1000, 'MIN_CLUSTER_BINS', 3, 'MIN_EFFECT', 0, ...
        'RESP_SUFFIX', '_daybal', 'WITHIN_SITE', true, 'RF_MARGIN_DEG', 0.5, 'FALLBACK_ALL', false, ...
        'SNR_THR', snr, 'NORM', 'z', 'STIM_BASE', true, 'SEL_BASE', true, 'RESP_SEL', 'sig');
    D = compute_tier_along('V1', P);
    p = D.pOne(D.inAll & isfinite(D.pOne));
    s = sprintf('%s SNR %.1f: %d sites at all widths; modulated P<.05 %d, P<.1 %d, P<.2 %d', M, snr, numel(p), ...
        nnz(p < 0.05), nnz(p < 0.1), nnz(p < 0.2));
    late = D.tC >= 300 & D.tC <= 500;
    for t = 1:3
        v = mean(D.resp(t).siteTD(:, late), 2);  i = find(D.resp(t).sigBin, 1);
        s = [s sprintf('\n   tier %d (P<.05 sites, n=%d): late t %.1f, onset %s', t, numel(v), mean(v) / (std(v) / sqrt(numel(v))), mat2str(D.tC(i)))]; %#ok<AGROW>
    end
    out{end + 1} = s; %#ok<AGROW>
end
fprintf('\n%s\n', out{:});
