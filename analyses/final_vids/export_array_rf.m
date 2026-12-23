% EXPORT_ARRAY_RF  True RF position on the example stimulus and normalised activity per time bin
% of every selected site of each activity job (2026-12-18, user: per-array movie "use the true RF
% squares on the example stimulus"). Re-runs the job (styleB_jobs) up to its projection with
% capture_example.m. Array = ceil(channel / 64).
%   Workspace: Monkeys (default {'N','F'}), Areas (default {'V1','V4','IT'}).
% Saves results/clean_vids/cache_dense/<Mk>_act_<area>_rfex.mat: X, Y (px on the example stimulus),
% chan (channel), V (sites x time bins, normalised activity, clipped as in the movies), tw.
repo = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
res = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results';
here = fullfile(repo, 'analyses', 'final_vids');
if ~exist('Monkeys', 'var'), Monkeys = {'N', 'F'}; end
if ~exist('Areas', 'var'), Areas = {'V1', 'V4', 'IT'}; end
for mk = Monkeys
    for a = Areas
        setPathsA(repo, mk{1});
        h = run_job(fullfile(here, 'styleB_jobs', sprintf('job_%s_%s_act_clean.m', mk{1}, a{1})));
        X = h.X; Y = h.Y; chan = h.chan; V = h.V; tw = h.tw; %#ok<NASGU>
        fprintf('RFEX %s %s: %d sites, arrays %s, x %.0f..%.0f, y %.0f..%.0f px\n', mk{1}, a{1}, numel(X), ...
            mat2str(unique(ceil(chan / 64))'), min(X), max(X), min(Y), max(Y));
        save(fullfile(res, 'clean_vids', 'cache_dense', sprintf('%s_act_%s_rfex.mat', mk{1}, a{1})), 'X', 'Y', 'chan', 'V', 'tw');
    end
end

function h = run_job(jobFile)
s = fileread(jobFile);
s = regexprep(s, '^make_activity_movie_clean\(', 'SPh = capture_example(', 'lineanchors');
tf = [tempname '.m']; fid = fopen(tf, 'w'); fwrite(fid, s); fclose(fid);
run(tf); close all force;
h = SPh;
if exist('RFrange', 'var'), h.chan = double(RFrange(SPh.S)); else, h.chan = double(SPh.S); end %#ok<NODEF>
h.chan = h.chan(:);
end

function setPathsA(repo, mk)
restoredefaultpath;
addpath(repo); addpath(genpath(fullfile(repo, 'core'))); addpath(genpath(fullfile(repo, 'utils')));
if mk == 'F', addpath(genpath(fullfile(repo, 'analyses_figaro'))); else, addpath(genpath(fullfile(repo, 'analyses'))); end
addpath(fullfile(repo, 'analyses', 'final_vids'), '-begin');
end
