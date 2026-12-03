% rebuild_width_ppd.m
% Rebuilds everything behind Fig_width_main after the px/deg fix (2026-11-19:
% cfg.pixPerDeg 44.82 -> 25.86 (N), 38.05 -> 22.85 (F), from the session logs).
% Degree-based rules (RF margin 0.5 deg, gap 1 deg, end 0.5 deg) now mean true degrees.
% Old outputs: *_ppdold.mat, results_thick/main_width_figure/ppd_old/.
% Optional: REBUILD_MONKEYS (default 'NF') to redo only some monkeys' decoder inputs.
if ~exist('REBUILD_MONKEYS', 'var'), REBUILD_MONKEYS = 'NF'; end
rbRepo = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
cd(rbRepo);  addpath(genpath(rbRepo));
rbTimer = tic;   % (en_insample.m uses t0 itself)
for rbM = REBUILD_MONKEYS
    clearvars -except rbM rbRepo rbTimer REBUILD_MONKEYS
    MONKEY = rbM;
    run(fullfile(rbRepo, 'analyses_thick_N', 'exploratory', 'signed_decoder', 'sd_compute.m'));
    fprintf('### sd_compute %s done (%.0f s)\n', rbM, toc(rbTimer));
    clearvars -except rbM rbRepo rbTimer REBUILD_MONKEYS
    MONKEY = rbM;  SNR_THR = 0.7 * (rbM == 'N') + 0.1 * (rbM == 'F');
    run(fullfile(rbRepo, 'analyses_thick_N', 'exploratory', 'elastic_net_decoder', 'en_insample.m'));
    fprintf('### en_insample %s done (%.0f s)\n', rbM, toc(rbTimer));
end
clearvars -except rbRepo rbTimer
run(fullfile(rbRepo, 'analyses_thick_N', 'exploratory', 'main_width_figure', 'width_resp_cache.m'));
fprintf('### width_resp_cache done (%.0f s)\n', toc(rbTimer));
clearvars -except rbRepo rbTimer
run(fullfile(rbRepo, 'analyses_thick_N', 'exploratory', 'main_width_figure', 'width_main_figure.m'));
fprintf('### width_main_figure done (%.0f s)\n', toc(rbTimer));
