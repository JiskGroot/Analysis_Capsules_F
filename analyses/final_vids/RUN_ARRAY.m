% RUN_ARRAY.m  Activity movies averaged per Utah array (2026-12-18, user: "a version where we have
% the whole array activity averaged over the square of that array", then "project all activities
% towards this example stimulus; taking the whole array position and project that").
%   - every layout (Nilson: colour pair; Figaro: layout group) is projected onto the example
%     stimulus exactly as in the smooth movies (same point caches); per array x layout the array's
%     sites form one square: centre = median projected RF centre, side = larger 10-90th percentile
%     range of the centres (>= 46 px), value = mean normalised activity of the sites (array_proj_prep.m)
%   - a pixel shows the mean of all squares covering it; squares with < MinSites sites dropped;
%     Figaro squares beyond the Nilson reach dropped (as the smooth movies)
%   - colour scale, fade, opacity, stimulus outline and speed (120 ms of data per second) as the
%     smooth activity movies; ActStepTag '_5ms' = 10-ms windows every 5 ms (24 frames/s)
% Earlier versions: territories of the pooled dots (flat; results/clean_vids/array_v1_territories)
% and true RF squares on the example stimulus only (results/clean_vids/array_v2_true_rf;
% export_array_rf.m + array_square_prep.m).
% Output: results/clean_vids/array/<Mk>_act_<area>_stim<038|037>_array.mp4, combined V1|V4|IT in
% final_vids/<Nilson|Figaro>/act_array/combined, and final_vids/compare/act_array_Nilson_vs_Figaro_V1V4IT.mp4
repo = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
root = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules';
addpath(fullfile(repo, 'analyses', 'final_vids'), '-begin'); addpath(fullfile(repo, 'analyses_figaro', 'movie_v2'));
cacheDir = fullfile(root, 'results', 'clean_vids', 'cache_dense');
outDir = fullfile(root, 'results', 'clean_vids', 'array'); if ~exist(outDir, 'dir'), mkdir(outDir); end
if ~exist('Monkeys', 'var'), Monkeys = {'N', 'F'}; end
if ~exist('Areas', 'var'), Areas = {'V1', 'V4', 'IT'}; end
tStart = -100; MinSites = 3; linkPx = 46;
if ~exist('ActStepTag', 'var'), ActStepTag = '_5ms'; end
stim = struct('N', 38, 'F', 37); name = struct('N', 'Nilson', 'F', 'Figaro');
ld = @(mk, ty, ar) setfield(load(fullfile(cacheDir, sprintf('%s_%s_%s.mat', mk, ty, ar))), 'kind', ty); %#ok<SFLD>
ldAct = @(mk, ar) setfield(load(fullfile([cacheDir ActStepTag], sprintf('%s_act_%s.mat', mk, ar))), 'kind', 'act'); %#ok<SFLD>
ptsDir = fullfile(root, 'results', 'clean_vids', 'cache');
geo = struct('F', densify_geometry(ld('F', 'att', 'V1')), 'N', densify_geometry(ld('N', 'att', 'V1')));
for mk = Monkeys
    files = {};
    for ar = Areas
        E = ldAct(mk{1}, ar{1});
        P = load(fullfile(ptsDir, sprintf('%s_%s_act_points%s.mat', mk{1}, ar{1}, ActStepTag)));
        ids = load(fullfile(ptsDir, sprintf('%s_%s_act_points_ids.mat', mk{1}, ar{1})));
        assert(isequal(P.tw, E.tw) && numel(P.X) == numel(ids.chan), 'caches of %s %s do not match', mk{1}, ar{1});
        E.frames = find(E.tw(:, 1) >= tStart & (1:numel(E.tC))' <= E.frames(end))';
        if mk{1} == 'F', maxPx = nilson_reach(ldAct('N', ar{1}), geo.N); else, maxPx = inf; end
        [E2, M] = array_proj_prep(E, P, ids, geo.(mk{1}), maxPx, MinSites);
        fps = 12 * 10 / median(diff(E.tC));   % 120 ms of data per second, as the smooth activity movies
        M.alphaMax = 0.75; M.fade = [0.10 0.35]; M.outline = [2 0.6]; M.fps = fps;
        of = fullfile(outDir, sprintf('%s_act_%s_stim%03d_array.mp4', mk{1}, ar{1}, stim.(mk{1})));
        tri_movie(E2, M, of, [name.(mk{1}) ' ' ar{1} ' per array']);
        files{end + 1} = of; %#ok<AGROW>
    end
    d = fullfile(root, 'final_vids', name.(mk{1}), 'act_array', 'combined'); if ~exist(d, 'dir'), mkdir(d); end
    for k = 1:numel(Areas)
        da = fullfile(root, 'final_vids', name.(mk{1}), 'act_array', Areas{k}); if ~exist(da, 'dir'), mkdir(da); end
        copyfile(files{k}, da);
    end
    combine_area_movies(files, Areas, fullfile(d, sprintf('%s_act_array_V1V4IT_stim%03d.mp4', mk{1}, stim.(mk{1}))));
end
% Nilson above Figaro
r = fullfile(root, 'final_vids');
N = read(VideoReader(fullfile(r, 'Nilson', 'act_array', 'combined', 'N_act_array_V1V4IT_stim038.mp4')));
F = read(VideoReader(fullfile(r, 'Figaro', 'act_array', 'combined', 'F_act_array_V1V4IT_stim037.mp4')));
n = min(size(N, 4), size(F, 4)); w = size(N, 2);
vw = VideoWriter(fullfile(r, 'compare', 'act_array_Nilson_vs_Figaro_V1V4IT.mp4'), 'MPEG-4'); vw.FrameRate = fps; vw.Quality = 95; open(vw);
for k = 1:n
    f = imresize(F(:, :, :, k), [round(size(F, 1) * w / size(F, 2)) w]);
    fr = [N(:, :, :, k); f]; writeVideo(vw, fr(1:2 * floor(end / 2), 1:2 * floor(end / 2), :));
end
close(vw);
ts = [75 155 315]; ks = round((ts + 95) / (120 / fps)) + 1;
P = arrayfun(@(k) [N(:, :, :, k); imresize(F(:, :, :, k), [round(size(F, 1) * w / size(F, 2)) w])], ks, 'UniformOutput', false);
imwrite(imresize(cat(2, P{:}), 0.5), fullfile(r, 'logs', 'tri', 'array_N_vs_F_act.png'));
