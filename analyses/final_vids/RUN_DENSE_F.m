% RUN_DENSE_F.m  Figaro clean movies (style B) densified to Nilson's RF count (2026-12-09/10).
%
% Needs the reduced frame-data exports in results/clean_vids/cache_dense/<M>_<type>_<area>.mat
% for both monkeys (export_dense_cache.m; activity exports with the signed fields Vs/Gs).
%
% Per type x area: the Nilson real-RF count per class is the target (att/dec: target arm,
% distractor arm; act: on target arm, on distractor arm, background); densify_export adds
% 4-nearest-neighbour dots to Figaro (same class only, inverse-distance-weighted mean per
% 10-ms bin). 2026-12-10: arm dots fill the whole capsule of their arm (densify_geometry);
% background dots only borrow from background RFs at a similar distance from the object
% (DistWeight 2, reach 46 px = one capsule width of stimulus 37); activity is averaged
% signed and suppression is drawn in blue (style_frame). Earlier versions are kept in
% results/clean_vids/dense_plainmean (12-09 plain mean) and dense_idw_v1 (12-09 1/d^2).
% Movies go to results/clean_vids/dense/F_<type>_<area>_stim037_dense_B.mp4; counts to
% final_vids/logs/dense/dense_counts.csv; build_final_vids.m copies them into
% final_vids/Figaro/<type>_dense/.
% 2026-12-10 (later): activity is drawn with S.signed = true (style_frame): no fading,
% every unit at full opacity, colour by own signed value on a diverging scale (divStops.m:
% pale at spontaneous, yellow -> deep red above, pale -> deep blue below) with a key.
% The fading versions are kept in results/clean_vids/styleB_supp_fade and dense_v2_fade.
% 2026-12-10 (latest): activity drops Figaro RFs further from the object than any Nilson
% RF of the area (drop_far_rfs / nilson_reach), and densify_export fills with Mode 'copy'
% (each new dot copies the time course of one of its 8 nearest real RFs, all equally
% likely; no smooth smears); islands of RFs cut off from the main cloud by a gap wider
% than one capsule width are dropped too (drop_far_rfs linkPx). Previous
% renders: results/clean_vids/dense_v3_meanfill.
% 2026-12-10 (medium act): activity is no longer filled to Nilson's count (too full, user)
% but to actMult x Figaro's own real count per class (arms x4, background x2, capped at
% Nilson): fills the gaps between the RF clusters along each arm, background stays sparse.
% Chosen from final_vids/logs/signed/mult_sheet_<area>.png (x2/x3/x4/x6). The full-density
% act movies are kept in results/clean_vids/dense_v4_fullact. att/dec stay at Nilson's count.
% 2026-12-10 (Nilson ratio): user picked arms x4 / bg x2, then asked to scale in- and
% out-of-object "similar to Nilson's count": now one fraction fr of Nilson's count for all
% three classes, fr = 4 x Figaro real on-object RFs / Nilson on-object RFs (V1 ~0.21,
% V4 ~0.30, IT ~0.77), so the on/off-object ratio is Nilson's and the arms look as at x4.
% Arms x4 / bg x2 renders: results/clean_vids/dense_v5_act442.
% 2026-12-10 (same distance): act fill takes neighbours only from real RFs at the same
% distance from the object (|dObj diff| <= distTol 10 px; on the arms all are 0), and
% picks the one to copy with Gaussian location weights (sd sigmaPx 23 px); background
% dots only where >= 4 such RFs lie within 46 px. Previous: results/clean_vids/dense_v6_ratio.
% 2026-12-10 (iterative mean, user): act value = 1/d-weighted mean of the 8 nearest dots of
% the same class (arm only from that arm, background only from background) at the same
% distance from the object (+-10 px); made in batches of 50 nearest-first, each batch may
% use real + already synthesized dots (Iterative). K 4 vs 8 looked the same
% (final_vids/logs/signed/k_sheet.png). Same-distance copy renders: dense_v7_samedist_copy.
% New-dot positions follow Nilson's spatial distribution (pos_bins: per class, bins of
% nearest arm x position along it x signed offset; new dots fill Figaro's shortfall
% against fr x Nilson per bin). Renders without that: dense_v8_itermean_uniformpos.
% Noise 0.5 (user: fill blended in too cleanly): each new dot gets 0.5 x the deviation of
% one real same-class same-distance neighbour from the mean of its 8 nearest real ones
% (final_vids/logs/signed/noise_sheet.png: 0 / 0.5 / 0.75 / 1). No noise: dense_v9_itermean_posN.
% 2026-12-10 (user): the attention dense movies use the same fill (iterative 1/d mean of
% the 8 nearest same-arm dots, Nilson-like positions, noise 0.5) at Nilson's full count.
% Copy-fill att renders: results/clean_vids/dense_v10_att_copy. dec keeps the copy fill.
repo = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
root = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules';
addpath(fullfile(repo, 'analyses', 'final_vids'), '-begin');
cacheDir = fullfile(root, 'results', 'clean_vids', 'cache_dense');
outDir = fullfile(root, 'results', 'clean_vids', 'dense'); if ~exist(outDir, 'dir'), mkdir(outDir); end
logDir = fullfile(root, 'final_vids', 'logs', 'dense'); if ~exist(logDir, 'dir'), mkdir(logDir); end
if ~exist('Types', 'var'), Types = {'act', 'att', 'dec'}; end
if ~exist('Areas', 'var'), Areas = {'V1', 'V4', 'IT'}; end
SB = struct('id', 'B', 'name', 'clean B', 'base', 'stim', 'under', 0, 'dots', 'soft', 'cmap', 'hot', 'dotScale', 1.3, 'signed', true);
reachPx = 46;                         % one capsule width of Figaro stimulus 37
linkPx = 46;                          % islands: gap wider than one capsule width to the main cloud
actMult = 4;                          % act: on-object dots = 4 x Figaro's real on-object RFs; the same
                                      % fraction of Nilson's count is used off the object
attMargin = struct('V1', 1.1, 'V4', 1.1, 'IT', 1.1);  % att threshold factor; user kept 1.1 for Figaro (2026-12-10)
% 2026-12-11 (user): new dots use ONLY the original (real) units as neighbours, no longer
% earlier synthesized dots (Iterative false): value = 1/d-weighted mean of the 8 nearest
% real units of the same class at the same distance from the object, + noise 0.5 (which
% then makes each new dot halfway between that mean and one of those real units).
% Iterative renders kept in results/clean_vids/dense_v11_iterative.
noiseAct = 0.5;                       % act: + 0.5 x a real neighbour's deviation from its local mean
distTol = 10;                         % act: neighbours only real RFs within 10 px of the same distance from the object
% arm capsules per monkey, from the V1 attention export (same stimulus image for all files)
gF = densify_geometry(loadE(cacheDir, 'F', 'att', 'V1'));
gN = densify_geometry(loadE(cacheDir, 'N', 'att', 'V1'));
rows = {};
for ty = Types
    for ar = Areas
        F0 = loadE(cacheDir, 'F', ty{1}, ar{1});
        N0 = loadE(cacheDir, 'N', ty{1}, ar{1});
        tgt = classCounts(N0, gN); tgtN = tgt;
        if strcmp(ty{1}, 'att')        % display threshold factor as Nilson (cache made at 1.1)
            F0.thr = F0.thr * attMargin.(ar{1}) / 1.1;
        end
        if strcmp(ty{1}, 'act')        % drop Figaro RFs further from the object than any Nilson RF
            reach = nilson_reach(N0, gN); [F0, nDrop] = drop_far_rfs(F0, gF, reach, false, linkPx);
            fprintf('far RFs %s: cutoff %.0f px (Nilson max), dropped %d Figaro dots\n', ar{1}, reach, nDrop);
            [lF, cls] = densify_classes(F0, gF);   % medium density, Nilson's in/out-object ratio
            nArm = nnz(lF <= 2 & ~F0.isSyn);       % Figaro real RFs on the two arms
            fr = min(1, actMult(1) * nArm / (tgtN.objT + tgtN.objD));
            fprintf('act %s: every class at %.3f x Nilson count\n', ar{1}, fr);
            for c = 1:numel(cls), tgt.(cls{c}) = round(fr * tgtN.(cls{c})); end
            actFrac.(ar{1}) = fr; %#ok<SAGROW>
        end
        if any(strcmp(ty{1}, {'act', 'att'}))   % iterative weighted mean, same class, same distance
            frPos = 1; if strcmp(ty{1}, 'act'), frPos = fr; end   % att: Nilson's full count
            fill = {'K', 8, 'Power', 1, 'Mode', 'mean', 'Iterative', false, 'DistTol', distTol, ...
                'PosBins', pos_bins(N0, gN, F0, gF, frPos), 'Noise', noiseAct};
        else                           % dec: copy fill as before
            fill = {'K', 8, 'Power', 0, 'Mode', 'copy'};
        end
        Fd = densify_export(F0, tgt, 'Geom', gF, 'ReachPx', reachPx, 'DistWeight', 2, fill{:});
        Fd.sup = double(gF.obj);
        of = fullfile(outDir, sprintf('F_%s_%s_stim037_dense_B.mp4', ty{1}, ar{1}));
        write_style_movie(Fd, of, SB, ['Figaro ' ar{1}]);
        for c = 1:numel(Fd.densify.info)
            in = Fd.densify.info(c);
            rows(end+1, :) = {ty{1}, ar{1}, in.class, in.nReal, tgtN.(in.class), tgt.(in.class), in.nNew, Fd.dotPx}; %#ok<SAGROW>
        end
    end
end
T = cell2table(rows, 'VariableNames', {'type', 'area', 'class', 'figaro_real', 'nilson_real', 'target', 'figaro_new', 'dotPx'});
disp(T); csvName = 'dense_counts.csv'; if numel(Types) < 3, csvName = ['dense_counts_' strjoin(Types, '_') '.csv']; end
writetable(T, fullfile(logDir, csvName));

function E = loadE(cacheDir, mk, ty, ar)
E = load(fullfile(cacheDir, sprintf('%s_%s_%s.mat', mk, ty, ar)));
E.kind = ty;
end

function tgt = classCounts(E, g)
% real-RF count per class, same class rule as densify_export
[lab, cls] = densify_classes(E, g);
r = ~E.isSyn; tgt = struct();
for c = 1:numel(cls), tgt.(cls{c}) = nnz(r & lab == c); end
end
