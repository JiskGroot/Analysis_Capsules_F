% RUN_SMOOTH.m  Activity and attention movies, Nilson and Figaro, drawn as a smooth local
% mean of the REAL units: no dots and no synthesized data (2026-12-15, user chose this
% over dense dots, triangles and hexagons, then asked for it for both monkeys;
% examples in final_vids/logs/tri/area_example_*.png).
%   value at a pixel = Gaussian-weighted mean (sigma 16 px; capsule width 46 px in both
%   monkeys' stimuli) of the real units of the same class (target arm / distractor arm /
%   background for activity; arm 1 / arm 2 for attention), shown only inside that class's
%   region and faded out where fewer than ~2 units are near (field_prep.m). Colours,
%   frames, labels and key as the clean style-B movies (tri_movie.m).
%   activity: Figaro RFs further from the object than any Nilson RF dropped (as RUN_DENSE_F).
%   attention display threshold = the clean movies' (cache made at 1.1x the noise-based
%   threshold): Nilson V4 2.5x, IT 1.4x, V1 1.1x (2026-12-10); Figaro 1.1x everywhere.
% Workspace options: Monkeys ({'N','F'}), Types ({'act','att'}), Areas ({'V1','V4','IT'}).
% Output: results/clean_vids/smooth/<N|F>_<act|att>_<area>_stim<038|037>_smooth.mp4;
% build_final_vids copies them to final_vids/<Nilson|Figaro>/<act|att>_smooth.
repo = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
root = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules';
addpath(fullfile(repo, 'analyses', 'final_vids'), '-begin');
cacheDir = fullfile(root, 'results', 'clean_vids', 'cache_dense');
outDir = fullfile(root, 'results', 'clean_vids', 'smooth'); if ~exist(outDir, 'dir'), mkdir(outDir); end
if ~exist('Monkeys', 'var'), Monkeys = {'N', 'F'}; end
if ~exist('Types', 'var'), Types = {'act', 'att'}; end
if ~exist('Areas', 'var'), Areas = {'V1', 'V4', 'IT'}; end
linkPx = 46;
tStart = -100; fps = 8;   % 2026-12-17 (user); before: -50 (first bin -45 ms) and 10 frames/s
% activity, 2026-12-15 tweak (user: Nilson V1 looks great, make the others look as good):
% wider smoothing where RFs are larger or units sparser, and a clean outline (coverage
% from a 1.25x wider kernel, opacity 0 at 0.6 -> 1 at 1.5 unit-equivalents; kernels kept
% to 3 sigma). Colour-scale remaps (gamma, range from the map) were tried and only washed
% V4/IT out (final_vids/logs/tri/act_tweak_*.png). Attention uses the same settings since
% 2026-12-15 (user); its first version (sigma 16, CovN 2) is in results/clean_vids/smooth_v1_att.
actSigma = struct('N', struct('V1', 16, 'V4', 20, 'IT', 24), 'F', struct('V1', 20, 'V4', 24, 'IT', 28));
attMargin = struct('N', struct('V1', 1.1, 'V4', 2.5, 'IT', 1.4), 'F', struct('V1', 1.1, 'V4', 1.1, 'IT', 1.1));
stim = struct('N', 38, 'F', 37); name = struct('N', 'Nilson', 'F', 'Figaro');
ld = @(mk, ty, ar) setfield(load(fullfile(cacheDir, sprintf('%s_%s_%s.mat', mk, ty, ar))), 'kind', ty); %#ok<SFLD>
% activity in finer time steps (2026-12-18, user: same 10-ms window, more time points, more frames/s,
% same speed): ActStepTag '_5ms' = cache_dense_5ms (export_dense_cache with StepTag); '' = 10-ms steps
if ~exist('ActStepTag', 'var'), ActStepTag = '_5ms'; end
ldAct = @(mk, ar, ty) setfield(load(fullfile([cacheDir ActStepTag], sprintf('%s_%s_%s.mat', mk, ty, ar))), 'kind', ty); %#ok<SFLD>
geo = struct('F', densify_geometry(ld('F', 'att', 'V1')), 'N', densify_geometry(ld('N', 'att', 'V1')));
for mk = Monkeys
    g = geo.(mk{1});
    for ty = Types
        for ar = Areas
            % attention too in 5-ms steps since 2026-12-18 (user: same time resolution / frames / frame rate)
            if any(strcmp(ty{1}, {'act', 'att'})), E = ldAct(mk{1}, ar{1}, ty{1}); else, E = ld(mk{1}, ty{1}, ar{1}); end
            % 2026-12-23 (user: Nilson IT attention started mid-arm, unlike the GC analysis): each distance from
            % the cue relative to its own end level, drawn from half of it (scale_att_own.m), so the movies show
            % when attention arrives; Nilson IT with the SNR > 0.7 sites (restrict_att_sites_N_IT.m). attOwn = false
            % = one threshold per area (attMargin); those movies: results/clean_vids/smooth_v11_att_onethreshold.
            % Onsets against the GC groups: final_vids/logs/tri/att_own_level_onsets.png
            if ~exist('attOwn', 'var'), attOwn = true; end
            if strcmp(ty{1}, 'att')
                if attOwn, E = scale_att_own(E, g.s0); else, E.thr = E.thr * attMargin.(mk{1}).(ar{1}) / 1.1; end
            end
            if strcmp(ty{1}, 'act') && strcmp(mk{1}, 'F')
                [E, nDrop] = drop_far_rfs(E, g, nilson_reach(ldAct('N', ar{1}, 'act'), geo.N), true, linkPx);
                fprintf('act %s: dropped %d far / synthetic dots\n', ar{1}, nDrop);
            end
            % 2026-12-17 (user): start at -100 ms (first frame = the -100..-90 ms bin, labelled
            % by its centre, -95 ms; was -45) and play a little slower (8 instead of 10 frames/s)
            E.frames = find(E.tw(:, 1) >= tStart & (1:numel(E.tC))' <= E.frames(end))';
            sa = actSigma.(mk{1}).(ar{1});      % activity and attention alike (2026-12-15)
            if strcmp(ty{1}, 'act')
                % 2026-12-23 (user: "the smoothing uses gaussians which make circles; it should be equal
                % and transition to gray at the edges"): even_prep = averages with enough units everywhere,
                % one equal blur, one outline around all units with a wide fade. Stills of the variants:
                % final_vids/logs/tri/even_*.png; version before: results/clean_vids/smooth_v9_act_roundpatches
                % Later that day (user: "should the smoothing not just be a gaussian over the spatial field"):
                % Split false = one field, arms and background not separated. Comparison with a plain
                % Gaussian: logs/tri/plain_gaussian_compare_155ms.png; separated version: smooth_v10_act_armsplit
                M = even_prep(E, g, 'Sigma', 0.75 * sa, 'Blur', 0.75 * sa, 'Nmin', 6, 'Reach', 110, 'Margin', 40, 'Edge', 36, 'Split', false);
            elseif strcmp(ty{1}, 'att')   % attention the same since 2026-12-18 (user)
                % activity, 2026-12-18 (user: smoothing went a bit too far; chose "half smoothing"
                % from final_vids/logs/tri/alt_act_*.png): value kernel half the area sigma, same
                % outline (MaskSigma), and where the half kernel holds almost no unit the mean at the
                % full sigma is used (no square holes). Full-sigma version: results/clean_vids/smooth_v5_act_fullsigma
                M = field_prep(E, g, 'Sigma', sa / 2, 'MaskSigma', 1.25 * sa, 'FillSigma', sa, 'CovLo', 0.6, 'CovN', 1.5);
            else
                M = field_prep(E, g, 'Sigma', sa, 'MaskSigma', 1.25 * sa, 'CovLo', 0.6, 'CovN', 1.5);
            end
            % 2026-12-16: SIMILARITY MERGE tried for activity, then the user preferred the plain
            % local mean and it was switched off again (useMerge = false); merge movies kept in
            % results/clean_vids/smooth_v3_merge_act. Description of the merge: (field_value.m, bilateral):
            % each unit weighted by distance (kernel 2.5x sigma) and by how close its value is
            % to the local mean (Gaussian, 0.2x the colour-scale top), so units with similar
            % activity pool into one common field and odd units count less. Still real units
            % only. Tried and not used: adaptive kernel size (over-merged, removed V1
            % suppression) and activity relative to the background median (IT arms not above
            % background); stills final_vids/logs/tri/merge_example_*, relbg_example_N.
            useMerge = false;
            % activity, 2026-12-17 (user: remove the spots where there is no activity and keep
            % the stimulus visible through the activity): transparent where |activity| is below
            % 0.10 of the colour scale, full opacity from 0.35 (smoothstep), peak opacity 0.75
            % (since 2026-12-23 a more gradual fade: 0.02 to 0.55)
            % instead of 0.92, and a thin white stimulus outline (2 px, 60%). Making the activity
            % extra see-through on the arms was tried and washed out the arm activity
            % (final_vids/logs/tri/fade_example_*, fade2_example_*). Version without these:
            % results/clean_vids/smooth_v2_act.
            if strcmp(ty{1}, 'act'), M.alphaMax = 0.75; M.fade = [0.02 0.55]; M.outline = [2 0.6]; end
            if useMerge && strcmp(ty{1}, 'act'), M.bilat = struct('ss', 2.5 * sa, 'sr', 0.2); end
            M.fps = fps;
            if strcmp(ty{1}, 'att') && attOwn, M.attKey = {'attention, relative to end level', '50%', '100%'}; end
            % 2026-12-18 (user): activity at 1.5x the speed (2x was too fast) = 120 ms of data per second:
            % 12 frames/s with 10-ms steps, 24 frames/s with 5-ms steps
            if any(strcmp(ty{1}, {'act', 'att'})), M.fps = 1.5 * fps * 10 / median(diff(E.tC)); end   % attention too since 2026-12-18
            of = fullfile(outDir, sprintf('%s_%s_%s_stim%03d_smooth.mp4', mk{1}, ty{1}, ar{1}, stim.(mk{1})));
            tri_movie(E, M, of, [name.(mk{1}) ' ' ar{1}]);
            fprintf('smooth movie: %s\n', of);
        end
    end
end
