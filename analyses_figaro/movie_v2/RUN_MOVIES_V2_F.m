% RUN_MOVIES_V2_F.m — Figaro lines activity + attention movies (movie_v2) for
% V1, V4 and IT. The original movies (analyses_figaro/movie/) are not touched.
%
% Step 0 (once, ~10 min): build_resp_daycorr_F.m writes the day-corrected
% Resp_/SNR_capsules_F_d12_daycorr.mat files used when UseDayCorrected = true.
% Outputs: results/fig_figaro/movie_v2_daycorr/{V1,V4,IT}/*.mp4

repoRoot = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
addpath(repoRoot);
addpath(genpath(fullfile(repoRoot, 'analyses_figaro')));
addpath(genpath(fullfile(repoRoot, 'core')));
addpath(genpath(fullfile(repoRoot, 'utils')));
v2Dir = fullfile(repoRoot, 'analyses_figaro', 'movie_v2');

cfg0 = config_figaro();
if exist(fullfile(cfg0.matDir, 'Resp_capsules_F_d12_daycorr.mat'), 'file') ~= 2
    run(fullfile(v2Dir, 'build_resp_daycorr_F.m'));
end

scripts = {'Make_V1_activity_movie_v2', 'Make_V4_activity_movie_v2', 'Make_IT_activity_movie_v2', ...
           'Make_V1_attention_movie_v2', 'Make_V4_attention_movie_v2', 'Make_IT_attention_movie_v2'};
if ~exist('ONLY', 'var'), ONLY = scripts; end
status = cell(numel(scripts), 1);
for si = 1:numel(scripts)
    if ~ismember(scripts{si}, ONLY), status{si} = 'skipped'; continue; end
    fprintf('\n######## %s ########\n', scripts{si});
    try
        runOne(fullfile(v2Dir, [scripts{si} '.m']));
        status{si} = 'ok';
    catch ME
        status{si} = ['FAILED: ' ME.message];
        fprintf(2, '%s\n', getReport(ME, 'extended', 'hyperlinks', 'off'));
    end
    close all force;
end
fprintf('\n==== movie_v2 summary ====\n');
for si = 1:numel(scripts), fprintf('%-28s %s\n', scripts{si}, status{si}); end

function runOne(p)
% run each driver in its own workspace so settings do not leak between scripts
run(p);
end
