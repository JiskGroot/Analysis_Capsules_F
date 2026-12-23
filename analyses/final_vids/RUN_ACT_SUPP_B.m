% RUN_ACT_SUPP_B.m  Clean activity movies (style B, not densified) with suppression drawn
% (2026-12-10), both monkeys, from the reduced exports in results/clean_vids/cache_dense
% (export_dense_cache.m, which carries the signed values Vs/Gs and thrNeg/bot).
%
% Until 2026-12-09 the clean activity movies showed only activity above spontaneous: the
% export clipped values and gate at 0 and style B drew only positive dots, so suppression
% (blue in the original movies, plot_projected_activity_on_example_stim) was invisible.
% Now style_frame draws dots whose gate field is below -thrNeg in blue (light -> deep
% blue from -thrNeg to bot). Positive dots are unchanged. Overwrites
% results/clean_vids/styleB/<M>_act_<area>_stimNNN_B.mp4; the previous versions are in
% results/clean_vids/styleB_nosupp. (Re-running RUN_STYLE_B.m gives the same result.)
% 2026-12-10 (later): activity is drawn with S.signed = true (style_frame): no fading,
% every unit at full opacity, colour by own signed value on a diverging scale (divStops.m:
% pale at spontaneous, yellow -> deep red above, pale -> deep blue below) with a key.
% The fading versions are kept in results/clean_vids/styleB_supp_fade and dense_v2_fade.
% 2026-12-10 (latest): Figaro shows real RFs only (synthetic on-object fill dropped, it
% read as smears) and none further from the object than any Nilson RF of the area
% (drop_far_rfs / nilson_reach), and no islands cut off from the main cloud by a gap
% wider than one capsule width (46 px). Previous Figaro renders: results/clean_vids/styleB_v3_withfill.
repo = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
root = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules';
addpath(fullfile(repo, 'analyses', 'final_vids'), '-begin');
cacheDir = fullfile(root, 'results', 'clean_vids', 'cache_dense');
outDir = fullfile(root, 'results', 'clean_vids', 'styleB');
SB = struct('id', 'B', 'name', 'clean B', 'base', 'stim', 'under', 0, 'dots', 'soft', 'cmap', 'hot', 'dotScale', 1.3, 'signed', true);
stim = struct('N', 38, 'F', 37); nm = struct('N', 'Nilson', 'F', 'Figaro');
if ~exist('Monkeys', 'var'), Monkeys = {'N', 'F'}; end
if ~exist('Areas', 'var'), Areas = {'V1', 'V4', 'IT'}; end
gN = densify_geometry(loadAtt(cacheDir, 'N'));
for mk = Monkeys
    g = densify_geometry(loadAtt(cacheDir, mk{1}));
    for ar = Areas
        E = load(fullfile(cacheDir, sprintf('%s_act_%s.mat', mk{1}, ar{1}))); E.kind = 'act';
        assert(isfield(E, 'Vs'), 'old export without signed values: re-run export_dense_cache.m');
        if strcmp(mk{1}, 'F')          % real RFs only, none further out than any Nilson RF
            EN = load(fullfile(cacheDir, sprintf('N_act_%s.mat', ar{1})));
            reach = nilson_reach(EN, gN); [E, nDrop] = drop_far_rfs(E, g, reach, true, 46);
            fprintf('far RFs %s: cutoff %.0f px (Nilson max), dropped %d Figaro dots incl. synthetic fill\n', ar{1}, reach, nDrop);
        end
        E.sup = double(g.obj);
        of = fullfile(outDir, sprintf('%s_act_%s_stim%03d_B.mp4', mk{1}, ar{1}, stim.(mk{1})));
        write_style_movie(E, of, SB, [nm.(mk{1}) ' ' ar{1}]);
        post = E.tC > 0 & E.tC <= 500;
        sN = mean(E.Gs(:, post) < -E.thrNeg & E.Vs(:, post) < 0, 'all');
        sP = mean(E.G(:, post) > E.thr & E.V(:, post) > 0, 'all');
        fprintf('SUPP %s act %s: thr %.3g top %.3g | thrNeg %.3g bot %.3g | dot-bins shown: active %.1f%%, suppressed %.1f%%\n', ...
            mk{1}, ar{1}, E.thr, E.top, E.thrNeg, E.bot, 100 * sP, 100 * sN);
    end
end

function E = loadAtt(cacheDir, mk)
E = load(fullfile(cacheDir, sprintf('%s_att_V1.mat', mk))); E.kind = 'att';
end
