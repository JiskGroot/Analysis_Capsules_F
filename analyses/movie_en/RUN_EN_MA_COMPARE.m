% RUN_EN_MA_COMPARE  Contribution movies with narrower sliding windows.
% Same per-bin decoder weights (en_timeresolved_<M>_bin10_ma8_insample.mat);
% only the sliding average of weights and T - D changes: 2, 4 and 8 bins
% (20, 40, 80 ms). Renders the 2- and 4-bin movies (8 exists) and a
% side-by-side stills figure per monkey.

maList = [2 4 8];
centres = [80 120 160 200 240 300 400];
for monkey = {'N', 'F'}
    M = monkey{1};
    PP = en_paths(M);
    enFile = fullfile(PP.outDir, sprintf('en_timeresolved_%s_bin10_ma8_insample.mat', M));
    MMs = cell(1, numel(maList));
    for i = 1:numel(maList)
        for a = 1:numel(PP.areas)
            done = dir(fullfile(PP.outDir, sprintf('%s_attention_contrib_%s_bin10_ma%d_insample_K*_stim038_latescale.mp4', ...
                PP.areas{a}, M, maList(i))));
            MMs{i}.(PP.areas{a}) = en_movie_render_N('Monkey', M, 'Area', PP.areas{a}, ...
                'Value', 'contrib', 'EnFile', enFile, 'Scale', 'late', ...
                'MABins', maList(i), 'RenderMovie', isempty(done));
        end
    end
    en_ma_compare(M, MMs, maList, centres, ...
        fullfile(PP.outDir, sprintf('contrib_window_compare_%s.png', M)));
end
