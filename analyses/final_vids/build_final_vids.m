% build_final_vids.m — collect the final lines-dataset movies into
%   Capsules/final_vids/<Nilson|Figaro>/<act|att|dec>/<V1|V4|IT|combined>/
% (2026-12-02). Copies, never moves; sources stay where they are.
%
% Every movie has the target on the same (shallow) arm:
%   Nilson = example stimulus 38, Figaro = example stimulus 37 (same layout as
%   F 38 with target/distractor swapped, arm colours as N 38).
% act = activity during stimulus presentation, all selected sites incl. off-object RFs
% att = attended - unattended (T - D), sites on the curves only; files tagged _20ms / _10ms (bin size)
% dec = elastic-net decoder contribution: fixed late-window (300-500 ms) weight x per-quartet
%       T - D (contribfix, since 2026-12-02; per-bin weights gave an onset artifact),
%       in two sliding windows: files tagged _40ms (ma4) and _20ms (ma2)
% act_clean / att_clean / dec_clean = clean display versions (style B since 2026-12-07)
% act_dense / att_dense / dec_dense (Figaro only) = clean B densified to Nilson's RF count
% combined = V1 | V4 | IT side by side, built here with combine_area_movies.m
% manifest.csv lists source -> destination for every file.

root = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules';
R = fullfile(root, 'results');
out = fullfile(root, 'final_vids');
addpath('C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main\analyses_figaro\movie_v2');

% monkey, type, area, source (relative to results/), file-name tag
% Re-rendered 2026-12-03 with logs in final_vids/logs/ (Nilson files tagged _r1203).
% Selection made the same for both monkeys: attention uses all visually responsive
% (V1/V4) or all gated (IT) sites, never significant-only. Figaro SNR 0.5 where
% possible (V1, V4, IT attention mask); Figaro IT activity stays at 0.2 (15 sites at 0.5).
% Attention movies in 20-ms (d20) and 10-ms (d12) bins for both monkeys.
fv = 'fig_figaro\movie_v2_daycorr\';
L0 = {
 'Nilson','act','V1', 'V1_activity_movie_N_stim038_r1203.mp4', ''
 'Nilson','act','V4', 'V4_activity_movie_N_stim038_r1203.mp4', ''
 'Nilson','act','IT', 'IT_activity_movie_N_stim038_top5_0p70_r1203.mp4', ''
 'Figaro','act','V1', [fv 'V1\V1_activity_movie_F_stim037_snr0p50.mp4'], ''
 'Figaro','act','V4', [fv 'V4\V4_activity_movie_F_stim037_snr0p50.mp4'], ''
 'Figaro','act','IT', [fv 'IT\IT_activity_movie_F_stim037_allobj_snr0p20.mp4'], ''
};
for bt = {'d20', '_20ms'; 'd12', '_10ms'}'
    b = bt{1}; tg = bt{2};
    L0 = [L0; {
     'Nilson','att','V1', sprintf('V1_N_attentiondiff_movie_postaffine_K500_%s_r1203_allvis_snr0p70_wdprime.mp4', b), tg
     'Nilson','att','V4', sprintf('V4_attentiondiff_movie_postaffine_N_K500_%s_stim038_allvis_snr0p70_wdprime_r1203.mp4', b), tg
     'Nilson','att','IT', sprintf('IT_attentiondiff_movie_postaffine_N_K80_%s_stim038_pTD0p050_top5_0p70_allresp_r1203.mp4', b), tg
     'Figaro','att','V1', sprintf('%sV1\\V1_attentiondiff_movie_postaffine_F_K167_%s_stim037_allvis_snr0p50_wdprime.mp4', fv, b), tg
     'Figaro','att','V4', sprintf('%sV4\\V4_attentiondiff_movie_postaffine_F_K167_%s_stim037_allvis_snr0p50_wdprime.mp4', fv, b), tg
     'Figaro','att','IT', sprintf('%sIT\\IT_attentiondiff_movie_postaffine_F_K17_%s_stim037_pTD0p100_top5_0p50_allresp_mask0p50.mp4', fv, b), tg
    }]; %#ok<AGROW>
end
% "clean" display versions: act_clean / att_clean / dec_clean. Since 2026-12-07 in
% drawing style B (soft dots, no haze; chosen from final_vids/style_gallery), made
% by RUN_STYLE_B.m. Data/timing as the 12-04 clean method (10-ms bins, running
% median + per-bin low-rank projection, -50..500 ms). dec_clean = fixed late EN
% weight x T-D per 10-ms bin (no sliding window). The 12-04 style-A versions stay
% in results\clean_vids\*_clean.mp4 (not copied any more).
cv = ['clean_vids' filesep 'styleB' filesep];
for mkC = {'Nilson', 'N', 38; 'Figaro', 'F', 37}'
    for tyC = {'act', 'att', 'dec'}
        for arC = {'V1', 'V4', 'IT'}
            L0(end+1, :) = {mkC{1}, [tyC{1} '_clean'], arC{1}, ...
                sprintf('%s%s_%s_%s_stim%03d_B.mp4', cv, mkC{2}, tyC{1}, arC{1}, mkC{3}), ''}; %#ok<SAGROW>
        end
    end
end
% Figaro only: act_dense / att_dense / dec_dense = the style-B clean movies densified to
% Nilson's real-RF count per class with 4-nearest-neighbour dots (RUN_DENSE_F.m, 2026-12-09)
for tyC = {'act', 'att', 'dec'}
    for arC = {'V1', 'V4', 'IT'}
        L0(end+1, :) = {'Figaro', [tyC{1} '_dense'], arC{1}, ...
            sprintf('clean_vids%sdense%sF_%s_%s_stim037_dense_B.mp4', filesep, filesep, tyC{1}, arC{1}), ''}; %#ok<SAGROW>
    end
end
% act_smooth / att_smooth (both monkeys) = smooth local mean of the real units, no dots
% and no synthesized data (RUN_SMOOTH.m, 2026-12-15)
for mkC = {'Nilson', 'N', 38; 'Figaro', 'F', 37}'
    for tyC = {'act', 'att'}
        for arC = {'V1', 'V4', 'IT'}
            L0(end+1, :) = {mkC{1}, [tyC{1} '_smooth'], arC{1}, ...
                sprintf('clean_vids%ssmooth%s%s_%s_%s_stim%03d_smooth.mp4', filesep, filesep, mkC{2}, tyC{1}, arC{1}, mkC{3}), ''}; %#ok<SAGROW>
        end
    end
end
% decoder movies: fixed late weights, 40-ms and 20-ms windows
K = struct('N', struct('V1', 500, 'V4', 500, 'IT', 50), 'F', struct('V1', 74, 'V4', 119, 'IT', 50));
st = struct('N', 38, 'F', 37);
nm = struct('N', 'Nilson', 'F', 'Figaro');
L = L0;   % 5th column: file-name tag
for M = {'N', 'F'}
    for ma = [4 2]
        for a = {'V1', 'V4', 'IT'}
            src = fullfile(['movie_en_' M{1}], sprintf('%s_attention_contribfix_%s_bin10_ma%d_insample_K%d_stim%03d_latescale.mp4', ...
                a{1}, M{1}, ma, K.(M{1}).(a{1}), st.(M{1})));
            L(end+1, :) = {nm.(M{1}), 'dec', a{1}, src, sprintf('_%dms', 10 * ma)}; %#ok<SAGROW>
        end
    end
end
stimOf = containers.Map({'Nilson','Figaro'}, {'stim038','stim037'});
ini = containers.Map({'Nilson','Figaro'}, {'N','F'});

fid = fopen(fullfile(out, 'manifest.csv'), 'w');
if fid < 0, mkdir(out); fid = fopen(fullfile(out, 'manifest.csv'), 'w'); end
fprintf(fid, 'monkey,type,area,destination,source\n');
dest = containers.Map();
for i = 1:size(L, 1)
    [mk, ty, ar, src, tag] = L{i, :};
    s = fullfile(R, src);
    if exist(s, 'file') ~= 2
        fprintf(2, 'MISSING %s %s %s: %s\n', mk, ty, ar, s);
        continue;
    end
    d = fullfile(out, mk, ty, ar);
    if ~exist(d, 'dir'), mkdir(d); end
    f = fullfile(d, sprintf('%s_%s_%s_%s%s.mp4', ini(mk), ty, ar, stimOf(mk), tag));
    copyfile(s, f);
    dest(sprintf('%s|%s|%s|%s', mk, ty, tag, ar)) = f;
    fprintf(fid, '%s,%s,%s,%s,%s\n', mk, ty, ar, strrep(f, [root filesep], ''), ['results\' src]);
end

% combined V1 | V4 | IT per monkey x type x tag (only the areas that exist)
areas = {'V1','V4','IT'};
combos = {'act', ''; 'att', '_20ms'; 'att', '_10ms'; 'dec', '_40ms'; 'dec', '_20ms'; 'act_clean', ''; 'att_clean', ''; 'dec_clean', ''; 'act_dense', ''; 'att_dense', ''; 'dec_dense', ''; 'act_smooth', ''; 'att_smooth', ''};
for mk = {'Nilson','Figaro'}
    for c = 1:size(combos, 1)
        ty = combos(c, 1); tg = combos{c, 2};
        files = {}; labs = {};
        for a = areas
            k = sprintf('%s|%s|%s|%s', mk{1}, ty{1}, tg, a{1});
            if isKey(dest, k), files{end+1} = dest(k); labs{end+1} = a{1}; end %#ok<SAGROW>
        end
        if numel(files) < 2, continue; end
        d = fullfile(out, mk{1}, ty{1}, 'combined');
        if ~exist(d, 'dir'), mkdir(d); end
        f = fullfile(d, sprintf('%s_%s_%s_%s%s.mp4', ini(mk{1}), ty{1}, strjoin(labs, ''), stimOf(mk{1}), tg));
        combine_area_movies(files, labs, f);
        fprintf(fid, '%s,%s,combined,%s,built from the area files above\n', mk{1}, ty{1}, strrep(f, [root filesep], ''));
    end
end
fclose(fid);
fprintf('Done: %s\n', out);
