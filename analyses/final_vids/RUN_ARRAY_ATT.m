% RUN_ARRAY_ATT.m  Attention movies averaged per Utah array (2026-12-18, user: "do the same for the
% array movie attention"). Counterpart of RUN_ARRAY.m (activity):
%   - points = the 5-ms post-affine attention points of the smooth attention movies (build_att_fine.m),
%     one per site x layout on each arm; per array x layout x arm one square (att_array_prep.m),
%     value = mean T-D (target arm) or D-T (distractor arm) of the array's sites
%   - running median over time and threshold rule as the smooth attention movie (margins attMargin)
%   - 10-ms windows every 5 ms, 24 frames/s = 120 ms of data per second, start -100 ms
% Output: results/clean_vids/array/<Mk>_att_<area>_stim<038|037>_array.mp4, final_vids/<Monkey>/att_array/,
% final_vids/compare/att_array_Nilson_vs_Figaro_V1V4IT.mp4, still logs/tri/array_N_vs_F_att.png
repo = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
root = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules';
res = fullfile(root, 'results');
addpath(fullfile(repo, 'analyses', 'final_vids'), '-begin'); addpath(fullfile(repo, 'analyses_figaro', 'movie_v2'));
cacheDir = fullfile(res, 'clean_vids', 'cache_dense');
outDir = fullfile(res, 'clean_vids', 'array'); if ~exist(outDir, 'dir'), mkdir(outDir); end
if ~exist('Monkeys', 'var'), Monkeys = {'N', 'F'}; end
if ~exist('Areas', 'var'), Areas = {'V1', 'V4', 'IT'}; end
if ~exist('StepTag', 'var'), StepTag = '_5ms'; end
tStart = -100; MinSites = 3; medBins = 9;
% 2026-12-18 (user: a small inactive array inside a large active one left a hole / ring): squares with
% soft edges (raised-cosine taper over the outer half of the half-side, square_weights.m), threshold and
% colour scale still from the hard squares. Variants compared: final_vids/logs/tri/array_variants*_att.png;
% hard-square version: results/clean_vids/array_att_v1_hard
if ~exist('ArrOpt', 'var'), ArrOpt = struct('soft', 0.5); end
% margins: smooth-movie margins, except N V4 1.1 (2.5 put the threshold at the colour maximum here)
attMargin = struct('N', struct('V1', 1.1, 'V4', 1.1, 'IT', 1.4), 'F', struct('V1', 1.1, 'V4', 1.1, 'IT', 1.1));
if exist('MarginOverride', 'var'), attMargin = MarginOverride; end
stim = struct('N', 38, 'F', 37); name = struct('N', 'Nilson', 'F', 'Figaro');
C = fullfile(res, 'movie_v2_cache_daycorr');
attCache = struct('N', struct('V1', fullfile(res, 'post_affine_delta_points_allbins_stim38_d12_r1203_allvis_snr0p70_wdprime'), ...
                              'V4', fullfile(res, 'post_affine_delta_points_allbins_V4_N_stim038_d12_allvis_snr0p70_wdprime'), ...
                              'IT', fullfile(res, 'post_affine_delta_points_allbins_IT_N_stim038_d12_pTD0p050_top5_0p70_allresp_r1203')), ...
                  'F', struct('V1', fullfile(C, 'post_affine_delta_points_allbins_V1_F_stim037_d12_allvis_snr0p50_wdprime'), ...
                              'V4', fullfile(C, 'post_affine_delta_points_allbins_V4_F_stim037_d12_allvis_snr0p50_wdprime'), ...
                              'IT', fullfile(C, 'post_affine_delta_points_allbins_IT_F_stim037_d12_pTD0p100_top5_0p50_allresp_mask0p50')));
tall = struct('N', struct('V4', fullfile(root, 'data', 'data_mat', 'Tall_V4_lines_N.mat'), 'IT', fullfile(res, 'Tall_IT_lines_N.mat')), ...
              'F', struct('V4', fullfile(res, 'Tall_V4_lines_F.mat'), 'IT', fullfile(res, 'Tall_IT_lines_F.mat')));
ld = @(mk, ty, ar) setfield(load(fullfile(cacheDir, sprintf('%s_%s_%s.mat', mk, ty, ar))), 'kind', ty); %#ok<SFLD>
ldS = @(mk, ty, ar) setfield(load(fullfile([cacheDir StepTag], sprintf('%s_%s_%s.mat', mk, ty, ar))), 'kind', ty); %#ok<SFLD>
geo = struct('F', densify_geometry(ld('F', 'att', 'V1')), 'N', densify_geometry(ld('N', 'att', 'V1')));
for mk = Monkeys
    files = {};
    for ar = Areas
        E = ldS(mk{1}, 'att', ar{1});
        S = load([attCache.(mk{1}).(ar{1}) StepTag '.mat']); OUT = S.OUT;
        if strcmp(ar{1}, 'V1'), chanOfSite = (1:1024)';
        else, R = load(tall.(mk{1}).(ar{1}), 'RFrange'); chanOfSite = R.RFrange(:); end
        if mk{1} == 'F', maxPx = nilson_reach(ldS('N', 'act', ar{1}), geo.N); else, maxPx = inf; end
        [E2, M] = att_array_prep(E, OUT, chanOfSite, maxPx, geo.(mk{1}), MinSites, attMargin.(mk{1}).(ar{1}), medBins, ArrOpt);
        E2.frames = find(E2.tw(:, 1) >= tStart & (1:numel(E2.tC))' <= E.frames(end))';
        fps = 12 * 10 / median(diff(E2.tC));
        M.fps = fps;
        of = fullfile(outDir, sprintf('%s_att_%s_stim%03d_array.mp4', mk{1}, ar{1}, stim.(mk{1})));
        tri_movie(E2, M, of, [name.(mk{1}) ' ' ar{1} ' per array']);
        files{end + 1} = of; %#ok<AGROW>
    end
    d = fullfile(root, 'final_vids', name.(mk{1}), 'att_array', 'combined'); if ~exist(d, 'dir'), mkdir(d); end
    for k = 1:numel(Areas)
        da = fullfile(root, 'final_vids', name.(mk{1}), 'att_array', Areas{k}); if ~exist(da, 'dir'), mkdir(da); end
        copyfile(files{k}, da);
    end
    combine_area_movies(files, Areas, fullfile(d, sprintf('%s_att_array_V1V4IT_stim%03d.mp4', mk{1}, stim.(mk{1}))));
end
% Nilson above Figaro
r = fullfile(root, 'final_vids');
N = read(VideoReader(fullfile(r, 'Nilson', 'att_array', 'combined', 'N_att_array_V1V4IT_stim038.mp4')));
F = read(VideoReader(fullfile(r, 'Figaro', 'att_array', 'combined', 'F_att_array_V1V4IT_stim037.mp4')));
n = min(size(N, 4), size(F, 4)); w = size(N, 2);
vw = VideoWriter(fullfile(r, 'compare', 'att_array_Nilson_vs_Figaro_V1V4IT.mp4'), 'MPEG-4'); vw.FrameRate = fps; vw.Quality = 95; open(vw);
for k = 1:n
    f = imresize(F(:, :, :, k), [round(size(F, 1) * w / size(F, 2)) w]);
    fr = [N(:, :, :, k); f]; writeVideo(vw, fr(1:2 * floor(end / 2), 1:2 * floor(end / 2), :));
end
close(vw);
ts = [165 195 255]; ks = round((ts + 95) / (120 / fps)) + 1;
P = arrayfun(@(k) [N(:, :, :, k); imresize(F(:, :, :, k), [round(size(F, 1) * w / size(F, 2)) w])], ks, 'UniformOutput', false);
imwrite(imresize(cat(2, P{:}), 0.5), fullfile(r, 'logs', 'tri', 'array_N_vs_F_att.png'));
