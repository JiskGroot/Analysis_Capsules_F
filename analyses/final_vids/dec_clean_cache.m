function cacheFile = dec_clean_cache(Monkey, Area, cacheDir)
% DEC_CLEAN_CACHE  Per-bin decoder-contribution points for the clean (style B)
% decoder movies (2026-12-07).
%
% Same values as the final_vids/dec movies (en_movie_render_N, Value 'contribfix':
% fixed late-window EN weight x per-quartet T - D at every projected point), but
% per 10-ms bin (MABins = 1) instead of a 40- or 20-ms sliding window, so the
% timing is that of the raw bins. The result is saved in the same OUT.bins format
% as the post-affine attention caches, so render_att_clean.m can draw it.
st = struct('N', 38, 'F', 37);
cacheFile = fullfile(cacheDir, sprintf('%s_%s_dec_points.mat', Monkey, Area));
if exist(cacheFile, 'file') == 2, return; end
PP = en_paths(Monkey);
enFile = fullfile(PP.outDir, sprintf('en_timeresolved_%s_bin10_ma8_insample.mat', Monkey));
M = en_movie_render_N('Monkey', Monkey, 'Area', Area, 'Value', 'contribfix', 'EnFile', enFile, ...
    'MABins', 1, 'ExampleStimulus', st.(Monkey), 'Scale', 'late', 'RenderMovie', false);
OUT = M.OUT;
tw = reshape([OUT.bins.timeWindow], 2, [])';
assert(all(diff(tw, 1, 2) == 10) && all(diff(tw(:, 1)) == 10), 'expected consecutive 10-ms bins');
save(cacheFile, 'OUT', '-v7.3');
fprintf('dec cache %s %s: %d bins %d..%d ms, %d points -> %s\n', Monkey, Area, size(tw, 1), ...
    tw(1, 1), tw(end, 2), numel(OUT.bins(1).delta), cacheFile);
end
