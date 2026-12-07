%% frame_fix_v4.m
% Correct the THINGS -> screen scale of the V4/IT RFs in the sameobj caches (2026-12-03).
% sameobj_pool.m maps THINGS RF centres into a data set's frame by a regression of THINGS V1
% centres on the V1 RF-file centres. The V1 RFs of one monkey form a tight cluster, so the
% noise in the THINGS centres flattens that slope (regression dilution): N 0.666 (comp_nat),
% 0.44-0.50 on the 2024 / grid sets.
% Independent checks all put the N comp_nat scale near 0.77:
%   onset response vs object coverage (frame_verify2): N comp_nat V4 needs x1.15 (0.766),
%     lines V4 raw THINGS 0.75, lines V1 0.725;
%   model-free RF peaks from the stimuli (frame_verify3): V4 x1.15-1.18;
%   px/deg: N THINGS px ~33.6 px/deg (THINGS RFs vs sparse-noise RFs) vs 25.86 on the
%     2022 rig -> 0.77.
% So the scale of any set = (px/deg of that set) / (px/deg of THINGS):
%   N THINGS 33.6 px/deg, F THINGS 26.85 px/deg (F comp_nat fit 0.851 = 22.85 / 26.85).
% Map: V4/IT centre = THK * (a/|a|) * THINGS + b. Rotation a/|a| from the old fit; offset b
% re-estimated for the new scale from the V1 sites of the set (median of V1 centre minus
% THK*rot*THINGS V1 centre), because a regression line passes through the V1 centroid and a
% new slope needs a new intercept. Radius = THK * THINGS radius.
% Old caches kept as obs_<M>_<ds>_olsfit.mat (the fix always starts from those).

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
CACHE = fullfile(ROOT, 'results', 'dataset_pooling', 'sameobj', 'cache');
THF = struct('N', [ROOT 'data\data_mat_thick\THINGS_RF1s_N.mat'], 'F', [ROOT 'data\data_mat\THINGS_RF1s_F.mat']);
PXTH = struct('N', 33.6, 'F', 26.85);
SETS = {'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
PPD.N = [25.86 22.85 25.86 28.93 22.85 25.62];
PPD.F = [22.85 22.85 22.85 22.85 22.85 25.62];
for M = 'NF'
    TH = load(THF.(M));
    cth = double(TH.all_centrex(:)) + 1i * double(TH.all_centrey(:)); sth = (double(TH.all_szx(:)) + double(TH.all_szy(:))) / 2;
    qq = double(TH.all_test_corr(:)); valid = isfinite(cth) & abs(cth) < 1000 & isfinite(sth) & sth > 0 & (isnan(qq) | qq >= 0.3);
    for k = 1:numel(SETS)
        f = fullfile(CACHE, sprintf('obs_%s_%s.mat', M, SETS{k})); fb = strrep(f, '.mat', '_olsfit.mat');
        if ~isfile(f), fprintf('%s %s: no cache\n', M, SETS{k}); continue; end
        if ~isfile(fb), copyfile(f, fb); end
        L_ = load(fb, 'Dk'); Dk = L_.Dk; s = Dk.site;
        q = find(s.area >= 2); x = cth(s.ch(q));
        ab = [x ones(numel(q), 1)] \ s.c(q); res = max(abs([x ones(numel(q), 1)] * ab - s.c(q)));
        assert(res < 1e-6, 'V4/IT centres are not one similarity map of THINGS');
        THK = PPD.(M)(k) / PXTH.(M); a = THK * ab(1) / abs(ab(1));
        v1 = find(s.area == 1 & isfinite(s.c)); v1 = v1(valid(s.ch(v1)));
        d = s.c(v1) - a * cth(s.ch(v1)); b = median(real(d)) + 1i * median(imag(d));
        dOld = s.c(v1) - ab(1) * cth(s.ch(v1));
        s.c(q) = a * x + b; s.r(q) = THK * sth(s.ch(q)) / 2;
        cq = mean(s.c(q)); cqOld = mean(ab(1) * x + ab(2));
        fprintf('%s %-20s scale %.3f -> %.3f (rot %.1f), offset (%+.1f %+.1f) -> (%+.1f %+.1f) px; V4/IT centroid moves %.1f px = %.2f deg; V1 median residual old %.1f new %.1f px (n V1 %d)\n', ...
            M, SETS{k}, abs(ab(1)), THK, angle(ab(1)) * 180 / pi, real(ab(2)), imag(ab(2)), real(b), imag(b), abs(cq - cqOld), abs(cq - cqOld) / PPD.(M)(k), ...
            median(abs(dOld - ab(2))), median(abs(d - b)), numel(v1));
        Dk.site = s; Dk.v4fix = struct('THK', THK, 'old', ab, 'b', b, 'rule', 'ppd/PXTH, offset from V1 median');
        save(f, 'Dk', '-v7.3');
    end
end
