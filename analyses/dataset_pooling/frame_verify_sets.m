%% frame_verify_sets.m
% Frame check for every animal set before pooling (2026-12-03).
% Per site, correlation across stimuli of the onset response (40-100 ms, mean over trials) with the
% fraction of its RF disc covered by either animal outline. RF positions and radii as in the sameobj
% caches (after frame_fix_v4), scaled about fixation by k (k = 1: the frame used) and shifted by
% (dx, dy). Fisher mean of r over sites; best k with a 95% site-bootstrap CI; then the best shift
% at k = 1. A correct frame peaks near k = 1, shift 0, for every set and area.
% Output: results/dataset_pooling/gap/frame_verify/fvs_log.txt, fvs.mat

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = fullfile(ROOT, 'results', 'dataset_pooling'); CACHE = fullfile(OUT, 'sameobj', 'cache');
OUTD = fullfile(OUT, 'gap', 'frame_verify');
if ~exist('SETS', 'var'), SETS = {'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}; end
if ~exist('MONKS', 'var'), MONKS = 'NF'; end
ANM = {'V1', 'V4'}; KS = 0.6:0.05:1.5; SH = -40:10:40; NB = 500; HX = 512; HY = 384; SNRMIN = 2; rng(5);
[gx, gy] = meshgrid(linspace(-1, 1, 9)); in_ = gx .^ 2 + gy .^ 2 <= 1; DISC = gx(in_) + 1i * gy(in_);
diary(fullfile(OUTD, 'fvs_log.txt')); diary on
fprintf('\n==== frame_verify_sets %s ====\n', datestr(now));
FV = struct('M', {}, 'ds', {}, 'area', {}, 'n', {}, 'rK', {}, 'kBest', {}, 'kCI', {}, 'rSh', {}, 'shBest', {});
for M = MONKS
    for k_ = 1:numel(SETS)
        ds = SETS{k_}; f = fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)); if ~isfile(f), continue; end
        Dk = load(f, 'Dk'); Dk = Dk.Dk; s = Dk.site;
        R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'trialStim', 'Wearly'); st = R.stim; ts = R.trialStim; We = double(R.Wearly);
        fh = fullfile(OUT, sprintf('resp_%s_%s_hi.mat', M, ds)); if isfile(fh), H = load(fh, 'Wearly'); We = [We; double(H.Wearly)]; end
        nSt = height(st); cnt = accumarray(ts, 1, [nSt 1]); okS = find(cnt > 0);
        % stimulus masks on the screen
        MK = false(2 * HY, 2 * HX, numel(okS));
        for j = 1:numel(okS)
            [pP, pS] = polys(st, okS(j), Dk.TPL);
            MK(:, :, j) = poly2mask(real(pP) + HX, HY - imag(pP), 2 * HY, 2 * HX) | poly2mask(real(pS) + HX, HY - imag(pS), 2 * HY, 2 * HX);
        end
        MK2 = reshape(MK, [], numel(okS));
        Avg = sparse(ts, 1:numel(ts), 1 ./ cnt(ts), nSt, numel(ts));
        for a = 1:2
            q = find(s.area == a & s.snr >= SNRMIN & ~s.noisy & isfinite(s.c));
            Es = (Avg(okS, :) * We(s.ch(q), :)')';            % sites x stimuli
            covk = @(z, r) cover(z, r, DISC, MK2, HX, HY);
            rK = zeros(numel(q), numel(KS));
            for i = 1:numel(KS), rK(:, i) = rowcorr(Es, covk(KS(i) * s.c(q), KS(i) * s.r(q))); end
            mK = mean(atanh(rK), 1, 'omitnan'); [~, ib] = max(mK);
            kb = zeros(NB, 1); okr = all(isfinite(rK), 2); zr = atanh(rK(okr, :));
            for b = 1:NB, w = randi(size(zr, 1), size(zr, 1), 1); [~, ii] = max(mean(zr(w, :), 1)); kb(b) = KS(ii); end
            rSh = nan(numel(SH));
            for ix = 1:numel(SH), for iy = 1:numel(SH)
                rSh(iy, ix) = mean(atanh(rowcorr(Es, covk(s.c(q) + SH(ix) + 1i * SH(iy), s.r(q)))), 'omitnan');
            end, end
            [~, im] = max(rSh(:)); [iy, ix] = ind2sub(size(rSh), im);
            fprintf('%s %-20s %s n %3d: r(k=1) %.3f, best k %.2f [%.2f %.2f] r %.3f; best shift (%+d %+d) px r %.3f\n', M, ds, ANM{a}, numel(q), ...
                tanh(mK(KS == 1)), KS(ib), prctile(kb, 2.5), prctile(kb, 97.5), tanh(mK(ib)), SH(ix), SH(iy), tanh(rSh(im)));
            FV(end + 1) = struct('M', M, 'ds', ds, 'area', a, 'n', numel(q), 'rK', tanh(mK), 'kBest', KS(ib), 'kCI', prctile(kb, [2.5 97.5]), 'rSh', tanh(rSh), 'shBest', [SH(ix) SH(iy)]); %#ok<SAGROW>
        end
    end
end
save(fullfile(OUTD, 'fvs.mat'), 'FV', 'KS', 'SH');
diary off

function C = cover(z, r, DISC, MK2, HX, HY)
P = z(:) + r(:) .* DISC.';                           % sites x disc points
px = round(real(P) + HX + 0.5); py = round(HY - imag(P) + 0.5);
ok = px >= 1 & px <= 2 * HX & py >= 1 & py <= 2 * HY;
idx = sub2ind([2 * HY, 2 * HX], min(max(py, 1), 2 * HY), min(max(px, 1), 2 * HX));
C = zeros(numel(z), size(MK2, 2));
for j = 1:size(MK2, 2), m = MK2(:, j); C(:, j) = mean(m(idx) & ok, 2); end
end

function r = rowcorr(A, B)
A = A - mean(A, 2); B = B - mean(B, 2);
r = sum(A .* B, 2) ./ sqrt(sum(A .^ 2, 2) .* sum(B .^ 2, 2));
end

function [pP, pS] = polys(st, gi, TPL)
cP = st.cls(gi); cS = 3 - cP;
pP = st.aP(gi) * TPL(cP).w(:) + st.bP(gi);
if st.refl(gi), pS = st.aS(gi) * conj(TPL(cS).w(:)) + st.bS(gi); else, pS = st.aS(gi) * TPL(cS).w(:) + st.bS(gi); end
end
