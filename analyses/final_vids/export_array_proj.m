% EXPORT_ARRAY_PROJ  Channel and stimulus group of every projected point of the activity movies
% (2026-12-18, user: per-array movie "project all activities towards this example stimulus; taking
% the whole array position and project that"). Re-runs each activity job (styleB_jobs) up to its
% projection with capture_ids.m and checks the points against the saved point cache.
%   Workspace: Monkeys (default {'N','F'}), Areas (default {'V1','V4','IT'}).
% Saves results/clean_vids/cache/<Mk>_<area>_act_points_ids.mat: chan, grp (one per point of
% <Mk>_<area>_act_points.mat, same order). Array = ceil(chan / 64).
repo = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
res = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results';
here = fullfile(repo, 'analyses', 'final_vids');
if ~exist('Monkeys', 'var'), Monkeys = {'N', 'F'}; end
if ~exist('Areas', 'var'), Areas = {'V1', 'V4', 'IT'}; end
for mk = Monkeys
    for a = Areas
        setPathsP(repo, mk{1});
        h = run_job(fullfile(here, 'styleB_jobs', sprintf('job_%s_%s_act_clean.m', mk{1}, a{1})));
        P = load(fullfile(res, 'clean_vids', 'cache', sprintf('%s_%s_act_points.mat', mk{1}, a{1})), 'X', 'Y');
        assert(numel(P.X) == numel(h.X) && max(abs(P.X(:) - h.X(:))) < 1e-6 && max(abs(P.Y(:) - h.Y(:))) < 1e-6, ...
            '%s %s: points differ from the saved point cache', mk{1}, a{1});
        chan = h.chan; grp = double(h.G(:)); %#ok<NASGU>
        fprintf('PTSIDS %s %s: %d points, %d channels, %d groups, arrays %s\n', mk{1}, a{1}, numel(h.X), ...
            numel(unique(chan)), numel(unique(grp)), mat2str(unique(ceil(chan / 64))'));
        save(fullfile(res, 'clean_vids', 'cache', sprintf('%s_%s_act_points_ids.mat', mk{1}, a{1})), 'chan', 'grp');
    end
end

function h = run_job(jobFile)
s = fileread(jobFile);
s = regexprep(s, '^make_activity_movie_clean\(', 'SPh = capture_ids(', 'lineanchors');
tf = [tempname '.m']; fid = fopen(tf, 'w'); fwrite(fid, s); fclose(fid);
run(tf); close all force;
h = SPh;
if exist('RFrange', 'var'), h.chan = double(RFrange(SPh.S)); else, h.chan = double(SPh.S); end %#ok<NODEF>
h.chan = h.chan(:);
end

function setPathsP(repo, mk)
restoredefaultpath;
addpath(repo); addpath(genpath(fullfile(repo, 'core'))); addpath(genpath(fullfile(repo, 'utils')));
if mk == 'F', addpath(genpath(fullfile(repo, 'analyses_figaro'))); else, addpath(genpath(fullfile(repo, 'analyses'))); end
addpath(fullfile(repo, 'analyses', 'final_vids'), '-begin');
end
