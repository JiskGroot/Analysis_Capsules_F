% explore_window_N.m
% Monkey N, final settings, restricted to one RF-distance window from the
% junction (Picture1-style comparison of widths at the same RF location).
% Writes results_thick/nature_explore_window_N.txt

cfg = config_thick();
P = struct('MONKEY', 'N', 'N_GC', 1, 'MIN_ALONG_PX', 0, 'MIN_GAP_PX', round(cfg.pixPerDeg), ...
    'SNR_THR', 0.7, 'EXCLUDE_OVERLAP', true, 'FIT_TRANGE', [-200 500], 'MIN_PAIRS', 20, ...
    'MIN_R2', 0.4, 'MIN_BOOT_OK', 0.5, 'MIN_SITES', 5, 'SITE_SEL', 'sig', 'ONE_SIDED', true, ...
    'pThresh', 0.05, 'N_BOOT', 200, 'SEED', 1, 'DO_RESP', false);
WINS = {[], [3.5 4.5], [3 5]};
fid = fopen(fullfile(cfg.resultsDir, 'nature_explore_window_N.txt'), 'w');
for w = 1:numel(WINS)
    P.ALONG_WIN_DEG = WINS{w};
    if isempty(WINS{w}), nm = 'all distances'; else, nm = sprintf('window %.1f-%.1f deg', WINS{w}); end
    fprintf(fid, '\n=== N %s ===\n', nm);
    for a = {'V1', 'V4', 'IT'}
        D = compute_tier_along(a{1}, P);
        fprintf(fid, '%s sites %3d | pairs/tier %s | lat %s CI-lo %s CI-hi %s | P thin-thick %.3f thin-med %.3f\n', ...
            a{1}, D.nSitesSig, mat2str(squeeze(sum(D.nPairsP, 3))'), mat2str(round(D.latP')), ...
            mat2str(round(D.latPCI(1, :))), mat2str(round(D.latPCI(2, :))), D.pLat.thinThick, D.pLat.thinMedium);
    end
end
fclose(fid);
