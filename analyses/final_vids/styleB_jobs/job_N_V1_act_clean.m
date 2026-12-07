% Nilson V1 activity movie: site selection as in analyses/line_stimuli/Analyse_Line_Stimuli.m
% (best SNR > 0.7, OR attention rescue pTD < 0.05 with >= 20 matched trials, OR colour p < 0.05),
% rendered with make_activity_movie_wrapper_safe (same call as the commented line there).
cfg = config();
res = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results';
S = load(fullfile(cfg.matDir, 'Tall_V1_lines_N.mat')); Tall_V1 = S.Tall_V1;
Sgeo = load(fullfile(cfg.logsDir, 'ObjAtt_lines_monkeyN_20220201_B1')); ALLCOORDS = Sgeo.ALLCOORDS;
Srt = load(fullfile(cfg.logsDir, 'RTAB384.mat')); RTAB384 = Srt.RTAB384;
hasEx = ~isempty(site_session_exclusions("N"));
fprintf('Session exclusions active: %d\n', hasEx);
R_snr = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'), "N", 'cfg', cfg);
if hasEx, SNR = compute_snr_per_color_sites(R_snr, Tall_V1, (1:512).', 'Verbose', false);
else, L = load(fullfile(cfg.matDir, 'SNR_V1_byColor_byWindow.mat')); SNR = L.SNR; end
bestSNR = max([SNR.yellowEarly(1:512), SNR.yellowLate(1:512), SNR.purpleEarly(1:512), SNR.purpleLate(1:512)], [], 2, 'omitnan');
OUTtd = attention_modulation_V1_3bin(R_snr, Tall_V1, SNR, struct('timeIdx', 3, 'excludeOverlap', true, 'verbose', false));
if exist(fullfile(cfg.matDir, 'ColorTune_balanced_V1.mat'), 'file') == 2 && ~hasEx
    L = load(fullfile(cfg.matDir, 'ColorTune_balanced_V1.mat')); CT = L.ColorTune;
else
    CT = compute_color_tuning_balanced_sites(R_snr, Tall_V1, (1:512).', find(bestSNR > 0.7), 'Verbose', false);
end
isCol = isfinite(CT.early.p(1:512)) & CT.early.p(1:512) < 0.05;
isMain = bestSNR > 0.7;
isRes = isfinite(OUTtd.pValueTD) & OUTtd.pValueTD < 0.05 & (OUTtd.wY + OUTtd.wP) >= 20;
keepSites = find(isMain | isRes | isCol);
fprintf('Main SNR-selected sites (bestSNR > 0.70): %d / 512\n', nnz(isMain));
fprintf('TD rescue-only sites (pTD < 0.050, matchedN >= 20): %d\n', nnz(isRes & ~isMain));
fprintf('Color rescue-only sites (pColor < 0.050): %d\n', nnz(isCol & ~isMain & ~isRes));
fprintf('Total kept sites (union): %d / 512\n', numel(keepSites));
R_resp = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, 'Resp_capsules_N_d12.mat'), "N", 'cfg', cfg);
fprintf('Trials per site over the 384 stimuli: median %g\n', median(sum(double(R_resp.nTrials(1:512,:)), 2)));
make_activity_movie_clean(fullfile('C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\clean_vids', 'V1_activity_movie_N_stim038_clean.mp4'), @plot_projected_activity_on_example_stim, struct('SigmaPx', 20, 'Title', 'Nilson V1', 'CacheFile', 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\clean_vids\cache\N_V1_act_points.mat', 'CacheOnly', 0), ...
    Tall_V1, ALLCOORDS, RTAB384, 38, R_resp, SNR, 'UseOnlyV1', true, 'OnlyOnObjects', false, ...
    'SiteIdx', keepSites, 'MarkerSize', 5);
