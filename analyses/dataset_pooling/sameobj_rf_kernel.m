function K = sameobj_rf_kernel(CACHE, REBUILD)
% Smoothing width of the same-object maps from the measured RF sizes: ONE
% Gaussian s.d. per area (deg of visual angle), used for every pool,
% dataset and figure (sameobj_field, sameobj_noclip, sameobj_coverage).
%   RF size  : site.r of cache/obs_<M>_<ds>.mat x 2 (V1 shapes RF files, V4/IT
%              THINGS maps, both in the dataset's true screen frame) / px per
%              deg. Size is taken as the full width at half maximum (THINGS
%              size = 2.2-2.3 x sparse-noise sigma, i.e. ~FWHM).
%   site     : SNR_day >= 5, not noisy; a channel recorded in several datasets
%              counts once (median over datasets)
%   area     : median over channels per monkey, then mean of N and F
%   s.d.     = size / 2.355
%   template : sdTpl = sd / K.degPerUnit, for maps drawn in the template frame
%              (sameobj_pool, sameobj_traces); degPerUnit = median over monkeys x
%              datasets of the animals' drawn scale (px per template unit / px per deg)
% K.sd (1x3, deg, V1/V4/IT; full RF size, scripts multiply by KFRAC), K.sdTpl, K.size (monkey x area, deg), K.n, K.perSet (table).
if nargin < 2, REBUILD = false; end
out = fullfile(CACHE, 'rf_kernel.mat');
if isfile(out) && ~REBUILD, L = load(out, 'K'); K = L.K; return; end
SETS = {'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
PPD.N = [25.86 22.85 25.86 28.93 22.85 25.62]; PPD.F = [22.85 22.85 22.85 22.85 22.85 25.62];   % as sameobj_field.m
T = table(); sc = nan(2, numel(SETS));
for M = 'NF'
    for k = 1:numel(SETS)
        L = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, SETS{k})), 'Dk'); s = L.Dk.site;
        R = load(fullfile(fileparts(fileparts(CACHE)), sprintf('resp_%s_%s.mat', M, SETS{k})), 'stim');
        sc(1 + (M == 'F'), k) = median(abs([R.stim.aP; R.stim.aS]), 'omitnan') / PPD.(M)(k);
        q = s.snrDay >= 5 & ~s.noisy & isfinite(s.r) & s.r > 0; n = sum(q);
        T = [T; table(repmat(string(M), n, 1), repmat(string(SETS{k}), n, 1), s.ch(q), s.area(q), 2 * s.r(q) / PPD.(M)(k), ...
            'VariableNames', {'M', 'ds', 'ch', 'area', 'size'})]; %#ok<AGROW>
    end
end
K.size = nan(2, 3); K.n = zeros(2, 3); MK = 'NF';
for im = 1:2
    for a = 1:3
        q = T.M == MK(im) & T.area == a; [~, ~, j] = unique(T.ch(q));
        v = accumarray(j, T.size(q), [], @median); K.size(im, a) = median(v); K.n(im, a) = numel(v);
    end
end
K.sd = mean(K.size, 1) / 2.355;
K.scale = sc; K.degPerUnit = median(sc(:)); K.sdTpl = K.sd / K.degPerUnit;
K.perSet = groupsummary(T, {'area', 'M', 'ds'}, 'median', 'size');
save(out, 'K');
end
