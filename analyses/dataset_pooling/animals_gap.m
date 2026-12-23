%% animals_gap.m
% Lines-gap analysis (lines_gap_figure.m) applied to the animal sets (2026-12-03).
% Grey = comp_nat, scene = comp_back100 (city and jungle pictures kept apart).
% POOLED (default true since 2026-12-03): grey = comp_nat + nat_9pos4, scene = comp_back100 + comp_half +
% back_grid4 + back_grid_half_NEW1 (nat_xsection.m with POOL; input xs_obs_pool / xs_obs_F_pool, outputs *_pool).
% A layout = data set x picture (lay); city and jungle versions of a picture are the same layout.
% Sites pool across sets by unit (key = monkey_channel).
% These pictures cannot be warped onto one canonical picture (59-61 distinct croc-monkey
% layouts per 80 pairs), so every RF x picture pair is labelled in its OWN geometry and
% only the labels and distances are pooled.
%
%   T - D  = late (200-500 ms) response with the CROCODILE as target - same picture with the
%            monkey as target (T fixed = crocodile for all RFs); dashed = 40-100 ms
%   dT, dD = RF centre to the closest point of the T / D outline (deg, < 0 inside)
%   classes (RF centre rule, as for the lines):
%     2 on T, 4 on D
%     LABEL axes (default since 2026-12-03, user: label the animals like the lines): each animal = a line along its
%       long axis (principal axis of the filled outline, extent = outline projected on the axis).
%       The two axis lines cross at V; each axis is cut at V into arms starting at V (two arms when the other
%       line runs through the animal), as the two capsules of a lines stimulus start at the same point (axclass).
%       3 between: in a sector < 180 deg bounded by a T arm and a D arm, within both arms' lengths
%       1 outer side of T: beyond a T arm with no D arm on that side (reflex sector, or between two T arms),
%         projecting onto that T arm within its length (5 = same for D); behind V or past a tip: not used
%     3 between (LABEL across): T and D on opposite sides of the RF (angle closest-T / RF / closest-D >= ANGMIN = 120 deg; lines arms meet at 21-48 deg, so lines between RFs are >= 132 deg,
%       neither animal on the straight path to the other one's closest point); LABEL hull = old rule (inside the joint hull, sees D)
%     1 outer side of T (across): nearer T, and T lies on the straight path to the closest D point (5 = same for D)
%   gap = dT + dD of a between RF (edge-to-edge distance through the RF), u = dT / gap
% Rows V1 / V4 / IT; columns:
%   a  example picture with that area's RF centres coloured by T - D
%   b  cross-section vs distance from the T edge: on T, between, outer side of T; purple band = on D
%   c  between RFs split by gap width (terciles) vs distance from T edge
%   d  same vs relative position in the gap (CV R^2 absolute vs relative binning)
% Values in normMUA. Site = unit; per-site bin means -> mean over sites; 1000 site bootstraps.
% Sites as nat_xsection.m (max-SNR on the animal data: N 0.7, F 0.5).
% SEL = 'day5' (workspace, 2026-12-23): units with SNR_day >= 5 instead; reads xs_obs*_pool_day5, suffix _day5.
% Input : results/dataset_pooling/gap/nat_xsection/xs_obs.mat (N) and xs_obs_F.mat (F)
% Output: results/dataset_pooling/gap/animals_gap/ag_<M>_<grey|scene>.png/.pdf, ag_stats_<M>.txt

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = fullfile(ROOT, 'results', 'dataset_pooling'); CACHE = fullfile(OUT, 'sameobj', 'cache');
OUTD = fullfile(OUT, 'gap', 'animals_gap'); if ~isfolder(OUTD), mkdir(OUTD); end
XSF = fullfile(OUT, 'gap', 'nat_xsection');
NB = 1000; rng(1);
if ~exist('LABEL', 'var'), LABEL = 'axes'; end                 % 'axes' (default), 'across' (angle rule) or 'hull' (old rule)
if ~exist('ANGMIN', 'var'), ANGMIN = 120; end                  % min angle closest-T / RF / closest-D for between (deg)
if ~exist('POOLED', 'var'), POOLED = true; end
PSFX = ''; if POOLED, PSFX = '_pool'; end; XSFX = PSFX;                       % XSFX: nat_xsection input
if ~exist('SEL', 'var'), SEL = 'max'; end; if ~exist('MIN_TR', 'var'), MIN_TR = 0; end
SSFX = ''; if strcmp(SEL, 'day5'), SSFX = '_day5'; end; if MIN_TR > 0, SSFX = sprintf('%s_tr%d', SSFX, MIN_TR); end
XSFX = [XSFX SSFX];
if strcmp(LABEL, 'axes'), PSFX = [PSFX '_ax']; elseif ANGMIN ~= 120, PSFX = sprintf('%s_a%d', PSFX, ANGMIN); end
PSFX = [PSFX SSFX];
SETORD = {'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};   % lay = set index * 1000 + pic
EXDS = {'comp_nat', 'comp_back100'};                            % example pictures come from these sets
% Figaro V1 channels with broken THINGS RF fits (array 1, Pieter; see core/rf/rf_table_target_distractor.m, 2026-12-10):
% removed from all Figaro V1 analyses (2026-12-11). Their RF-file positions here look normal, but the user wants
% them out everywhere. The lines tables already contain none of them.
FBAD_V1 = [20 24 27 30 31 32 35 37 39 40 45 46 47 48 51 52 53 54 55 56 60 61 62 63 64];
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62]; CB = [0.93 0.52 0.10]; CO = [0.35 0.35 0.35];
CG = [0.99 0.75 0.45; 0.93 0.52 0.10; 0.60 0.30 0.02];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
XB = struct('N', 0.25, 'F', 0.5); MINS = struct('N', 5, 'F', 3); PPD = struct('N', 25.86, 'F', 22.85);
AREAS = {'V1', 'V4', 'IT'}; BGN = {'grey', 'scene'}; BGL = {'grey background (comp\_nat)', 'natural scene (comp\_back100)'};
if POOLED, BGL = {'grey background (comp\_nat + nat\_9pos4)', 'natural scene (comp\_back100 + comp\_half + back\_grid4 + back\_grid\_half; city + jungle)'}; end
cmap = divmap(CD, CT);
ALL = cell(2, 2);

for M = 'NF'
    if M == 'N', L_ = load(fullfile(XSF, ['xs_obs' XSFX '.mat']), 'X'); else, L_ = load(fullfile(XSF, ['xs_obs_F' XSFX '.mat']), 'X'); end
    fid = fopen(fullfile(OUTD, sprintf('ag_stats_%s%s.txt', M, PSFX)), 'w');
    fprintf(fid, 'animals_gap, monkey %s: T - D (T = crocodile), late 200-500 ms, normMUA; RF centre classes; site bootstrap %d.\n', M, NB);
    for k = 1:2
        Y = L_.X{k}; [~, dsi] = ismember(cellstr(Y.ds), SETORD); assert(all(dsi > 0)); Y.lay = dsi * 1000 + Y.pic;
        if M == 'F', bad = Y.area == 1 & ismember(Y.ch, FBAD_V1); fprintf('F %s: removed %d V1 rows of %d broken-RF channels\n', BGN{k}, nnz(bad), numel(unique(Y.ch(bad)))); Y = Y(~bad, :); end
        % ---- classes by RF centre (same rule for all areas, as for the lines)
        bg = Y.dC >= 0 & Y.dM >= 0;
        Y.cls = zeros(height(Y), 1);
        if strcmp(LABEL, 'hull')                                % old rule (until 2026-12-03)
            Y.cls(bg & Y.outerOK & ~Y.inHull & Y.dC < Y.dM) = 1; Y.cls(bg & Y.outerOK & ~Y.inHull & Y.dM <= Y.dC) = 5;
            Y.cls(Y.dC < 0) = 2; Y.cls(Y.between) = 3; Y.cls(Y.dM < 0) = 4;
        else
            % 'across' (default since 2026-12-03): the hull rule let RFs beside or under T count as between
            % (line of sight to any D outline point). Now, with nT / nD = closest T / D outline points:
            %   between   : T and D on opposite sides, angle nT-RF-nD >= ANGMIN, nothing in the way to either
            %   outer of T: nearer T and T lies on the straight path to the closest D point (D hidden behind T)
            %   (5 = outer of D, same with T and D swapped); anything else (beside both) is not used
            G = across_geom(Y, M, CACHE, OUT);
            Y.angTD = G.ang; Y.crossT = G.crossT; Y.crossD = G.crossD;
            btw = bg & G.ang >= ANGMIN & ~G.crossT & ~G.crossD;
            Y.cls(bg & ~btw & Y.dC < Y.dM & G.crossT) = 1; Y.cls(bg & ~btw & Y.dM <= Y.dC & G.crossD) = 5;
            if strcmp(LABEL, 'axes')
                Y.cls(:) = 0; btw = bg & G.axB; oT = bg & G.axOT & ~btw; oD = bg & G.axOD & ~btw;
                both = oT & oD; oT(both) = Y.dC(both) < Y.dM(both); oD(both) = ~oT(both);
                Y.cls(oT) = 1; Y.cls(oD) = 5;
                fprintf('%s %s: rule axes: between %d (across rule %d), outer T %d, not used %d of %d background\n', M, BGN{k}, nnz(btw), ...
                    nnz(bg & G.ang >= ANGMIN & ~G.crossT & ~G.crossD), nnz(oT), nnz(bg & ~btw & ~oT & ~oD), nnz(bg));
            end
            Y.cls(Y.dC < 0) = 2; Y.cls(btw) = 3; Y.cls(Y.dM < 0) = 4;
            fprintf('%s %s: rule across (angle >= %d): between %d (hull rule %d), outer T %d (hull rule %d)\n', M, BGN{k}, ANGMIN, ...
                nnz(Y.cls == 3), nnz(Y.between), nnz(Y.cls == 1), nnz(bg & Y.outerOK & ~Y.inHull & Y.dC < Y.dM));
        end
        Y.dT = Y.dC; Y.dD = Y.dM; Y.gap = Y.dC + Y.dM; Y.u = Y.dC ./ Y.gap;
        ALL{M == 'NF', k} = Y;
        % ---- example picture (most V1 RFs between / outer, all classes present)
        [I, pC, pM, pic, bkx, zAll, ppd] = example(M, Y(Y.ds == EXDS{k}, :), CACHE, OUT, PPD.(M));
        fig = figure('Units', 'centimeters', 'Position', [1 1 24 18], 'Color', 'w', 'Visible', 'off');
        fprintf(fid, '\n==== %s ====\n', BGN{k});
        for a = 1:3
            q = Y(Y.area == a, :); if isempty(q), continue; end
            [us, ~, sid] = unique(q.key); nS = numel(us); Wb = bootw(nS, NB);
            rmed = median(q.r); mn = MINS.(M);
            % ---- a: example picture, RF centres coloured by T - D
            ax = subplot(3, 4, 4 * (a - 1) + 1); hold(ax, 'on');
            if ~isempty(I), image(ax, 'XData', (1:size(I, 2)) - size(I, 2) / 2, 'YData', size(I, 1) / 2 - (1:size(I, 1)), 'CData', I); end
            plot(ax, real([pM; pM(1)]), imag([pM; pM(1)]), '-', 'Color', CD, 'LineWidth', 1.1);
            plot(ax, real([pC; pC(1)]), imag([pC; pC(1)]), '-', 'Color', CT, 'LineWidth', 1.1);
            e_ = q.ds == EXDS{k} & q.pic == pic & q.bk == bkx; ze = zAll(q.site(e_)); ve = q.v(e_); ce = q.cls(e_);
            cl = prctile(abs(q.v), 95);
            u0 = ce == 0 | ce == 5; scatter(ax, real(ze(u0)), imag(ze(u0)), 6, [0.7 0.7 0.7], 'o', 'LineWidth', 0.3);
            scatter(ax, real(ze(~u0)), imag(ze(~u0)), 13, ve(~u0), 'filled', 'MarkerEdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.25);
            colormap(ax, cmap); clim(ax, [-cl cl]); cb = colorbar(ax); cb.FontSize = 6;
            ap = [pC; pM]; xr = [min(real(ap)) max(real(ap))]; yr = [min(imag(ap)) max(imag(ap))]; w = max(diff(xr), diff(yr)) / 2 * 1.15;
            xl_ = mean(xr) + [-w w]; yl_ = mean(yr) + [-w w];
            if ~isempty(I)                                              % keep the view inside the bitmap
                xl_ = min(max(xl_, -size(I, 2) / 2), size(I, 2) / 2); yl_ = min(max(yl_, -size(I, 1) / 2), size(I, 1) / 2);
            end
            axis(ax, 'equal'); xlim(ax, xl_); ylim(ax, yl_); set(ax, 'XTick', [], 'YTick', []); box(ax, 'on');
            plot(ax, xl_(2) - 0.08 * diff(xl_) - [2 * ppd 0], (yl_(1) + 0.08 * diff(yl_)) * [1 1], 'w-', 'LineWidth', 1.5);
            text(ax, xl_(2) - 0.08 * diff(xl_) - ppd, yl_(1) + 0.08 * diff(yl_), ['2' char(176)], 'Color', 'w', 'FontSize', 6, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
            title(ax, sprintf('%s %s: %d sites, %d pictures', M, AREAS{a}, nS, numel(unique(q.lay))), 'FontSize', 8, 'FontWeight', 'normal');
            if a == 1, text(ax, 0.02, 0.98, {'\color[rgb]{0.18 0.55 0.34}T crocodile', '\color[rgb]{0.48 0.27 0.62}D monkey'}, 'Units', 'normalized', 'FontSize', 6, 'VerticalAlignment', 'top'); end
            % ---- b: cross-section
            ax = subplot(3, 4, 4 * (a - 1) + 2); hold(ax, 'on');
            xlo = -1.5; xe = [fliplr(0:-XB.(M):xlo - 1e-9), XB.(M):XB.(M):5];
            [mT, lT, hT, xT] = prof(q.v, sid, Wb, q.cls == 2, q.dT, xe, mn);
            [mB, lB, hB, xB] = prof(q.v, sid, Wb, q.cls == 3, q.dT, xe, mn);
            [mO, lO, hO, xO] = prof(q.v, sid, Wb, q.cls == 1, q.dT, xe, mn);
            eT = prof(q.vE, sid, [], q.cls == 2, q.dT, xe, mn); eB = prof(q.vE, sid, [], q.cls == 3, q.dT, xe, mn); eO = prof(q.vE, sid, [], q.cls == 1, q.dT, xe, mn);
            [dm, dci] = smean(q.v, sid, Wb, q.cls == 4);
            if isfinite(dm), fill(ax, [xlo 5 5 xlo], [dci(1) dci(1) dci(2) dci(2)], CD, 'EdgeColor', 'none', 'FaceAlpha', 0.15); plot(ax, [xlo 5], [dm dm], '-', 'Color', CD, 'LineWidth', 0.8); end
            yline(ax, 0, '-', 'Color', [0.78 0.78 0.78], 'LineWidth', 0.5); xline(ax, 0, '-', 'Color', [0.78 0.78 0.78], 'LineWidth', 0.5);
            xline(ax, rmed, ':', 'Color', [0.4 0.4 0.4]);
            band(ax, xT, mT, lT, hT, CT, 1.5); band(ax, xO, mO, lO, hO, CO, 1.5); band(ax, xB, mB, lB, hB, CB, 1.5);
            plot(ax, xT, eT, '--', 'Color', CT, 'LineWidth', 0.6); plot(ax, xO, eO, '--', 'Color', CO, 'LineWidth', 0.6); plot(ax, xB, eB, '--', 'Color', CB, 'LineWidth', 0.6);
            xlim(ax, [xlo 5]); xlabel(ax, 'distance from T edge (deg)'); ylabel(ax, 'T - D (normMUA)'); fmt(ax);
            if a == 1
                text(ax, 0.98, 0.98, {'\color[rgb]{0.18 0.55 0.34}on T', '\color[rgb]{0.93 0.52 0.10}between T and D', '\color[rgb]{0.35 0.35 0.35}outer side of T', '\color[rgb]{0.48 0.27 0.62}on D (band)', '\color[rgb]{0.4 0.4 0.4}dashed: 40-100 ms'}, ...
                    'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 6);
            end
            % ---- c/d: between RFs by gap width
            b3 = q.cls == 3; ge = prctile(q.gap(b3), [0 100/3 200/3 100]); ge(1) = -inf; ge(end) = inf; gt = discretize(q.gap, ge);
            axc = subplot(3, 4, 4 * (a - 1) + 3); hold(axc, 'on'); axd = subplot(3, 4, 4 * (a - 1) + 4); hold(axd, 'on');
            for ax_ = [axc axd], yline(ax_, 0, '-', 'Color', [0.78 0.78 0.78], 'LineWidth', 0.5); end
            lab = cell(3, 1);
            for t = 1:3
                sl = b3 & gt == t; gmed = median(q.gap(sl));
                [m1, l1, h1, x1_] = prof(q.v, sid, Wb, sl, q.dT, 0:XB.(M):10, mn); band(axc, x1_, m1, l1, h1, CG(t, :), 1.5);
                xline(axc, gmed, ':', 'Color', CG(t, :));
                [m2, l2, h2, x2_] = prof(q.v, sid, Wb, sl, q.u, 0:0.1:1, mn); band(axd, x2_, m2, l2, h2, CG(t, :), 1.5);
                lab{t} = sprintf('\\color[rgb]{%.2f %.2f %.2f}gap %.1f deg', CG(t, :), gmed);
            end
            xlim(axc, [0 max(4, prctile(q.gap(b3), 90))]); xlabel(axc, 'distance from T edge (deg)'); ylabel(axc, 'T - D'); fmt(axc);
            text(axc, 0.98, 0.98, lab, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 6);
            xlim(axd, [0 1]); set(axd, 'XTick', [0 0.5 1], 'XTickLabel', {'T edge', 'mid', 'D edge'}); xlabel(axd, 'relative position in gap'); fmt(axd);
            [r2a, r2r] = cvr2(q(b3, :), sid(b3), XB.(M));
            title(axd, sprintf('CV R^2 abs %.3f vs rel %.3f', r2a, r2r), 'FontSize', 7, 'FontWeight', 'normal');
            if a == 1, title(axc, 'between RFs, by gap width', 'FontSize', 7, 'FontWeight', 'normal'); end
            % ---- statistics
            pid = q.lay;
            fprintf(fid, '\n%s %s %s: %d sites, median RF radius %.2f deg; pictures %d, with outer-T RFs %d, with between RFs %d\n', M, BGN{k}, AREAS{a}, nS, rmed, ...
                numel(unique(pid)), numel(unique(pid(q.cls == 1))), numel(unique(pid(q.cls == 3))));
            clr = q.dT > q.r & q.dD > q.r; w0 = rmed; w1 = rmed + 1.5;
            names = {'on T (RF centre)', q.cls == 2; 'on D (RF centre)', q.cls == 4; ...
                sprintf('between, RF centre, 0-1.5 deg from T edge'), q.cls == 3 & q.dT <= 1.5; ...
                sprintf('outer side of T, RF centre, 0-1.5 deg'), q.cls == 1 & q.dT <= 1.5; ...
                sprintf('between, disc clear, %.1f-%.1f deg from T edge', w0, w1), q.cls == 3 & clr & q.dT >= w0 & q.dT <= w1; ...
                sprintf('outer side of T, disc clear, %.1f-%.1f deg', w0, w1), q.cls == 1 & clr & q.dT >= w0 & q.dT <= w1};
            bs = cell(size(names, 1), 1);
            for i = 1:size(names, 1)
                [m_, ci_, b_, n_] = smean(q.v, sid, Wb, names{i, 2}); [mE, ciE] = smean(q.vE, sid, Wb, names{i, 2}); bs{i} = b_;
                fprintf(fid, '   %-50s late %+.4f [%+.4f %+.4f]   early %+.4f [%+.4f %+.4f]  (%d sites, %d points, %d pictures)\n', names{i, 1}, m_, ci_, mE, ciE, n_, nnz(names{i, 2}), numel(unique(pid(names{i, 2}))));
            end
            for pr = [4 3; 6 5]'
                if ~isempty(bs{pr(1)}) && ~isempty(bs{pr(2)}) && numel(bs{pr(1)}) == numel(bs{pr(2)})
                    d_ = bs{pr(1)} - bs{pr(2)}; fprintf(fid, '   outer - between (%s): %+.4f [%+.4f %+.4f] (paired bootstrap)\n', names{pr(1), 1}(16:end), mean(d_), prctile(d_, [2.5 97.5]));
                end
            end
            fprintf(fid, '   between RFs, gap terciles (deg) %s; CV R^2 (site split-half x 50) absolute %.4f, relative %.4f\n', mat2str(round(prctile(q.gap(b3), [100/3 200/3]), 2)), r2a, r2r);
        end
        sgtitle(fig, sprintf('Monkey %s, %s: late T - D (T = crocodile), each picture labelled in its own geometry', M, BGL{k}), 'FontSize', 9);
        exportgraphics(fig, fullfile(OUTD, sprintf('ag_%s_%s%s.png', M, BGN{k}, PSFX)), 'Resolution', 250);
        exportgraphics(fig, fullfile(OUTD, sprintf('ag_%s_%s%s.pdf', M, BGN{k}, PSFX)), 'ContentType', 'vector');
        close(fig);
    end
    fclose(fid);
end
save(fullfile(OUTD, ['ag_obs' PSFX '.mat']), 'ALL', 'AREAS', 'BGN', '-v7.3');
fprintf('done: %s\n', OUTD);

%% ===================================================================
function [I, pC, pM, pic, bk, zAll, ppd] = example(M, Y, CACHE, OUT, ppd)
% picture with the most V1 RFs between or outer (centre rule); bitmap from vs03 if reachable
ds = char(Y.ds(1)); q = Y(Y.area == 1, :);
[g, kk] = findgroups(q(:, {'pic', 'bk'}));
sc = splitapply(@(c) 1000 * (any(c == 1) + any(c == 3)) + nnz(c == 1) * 3 + nnz(c == 3), q.cls, g);
[~, bi] = max(sc); pic = kk.pic(bi); bk = kk.bk(bi);
L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = L_.Dk; s = Dk.site;
keep = find(s.snr >= -inf & ~s.noisy); zAll = s.c(keep);   % same site list as the _all caches
R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim', 'trialStim'); st = R.stim;
key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
i2 = find(st.fg == 2); i1 = find(st.fg == 1);
[f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
g1 = pairs(pic, 1); cP = st.cls(g1); cS = 3 - cP;
pP = st.aP(g1) * Dk.TPL(cP).w(:) + st.bP(g1);
if st.refl(g1), pS = st.aS(g1) * conj(Dk.TPL(cS).w(:)) + st.bS(g1); else, pS = st.aS(g1) * Dk.TPL(cS).w(:) + st.bS(g1); end
if cP == 1, pC = pP; pM = pS; gi = pairs(pic, 1); else, pC = pS; pM = pP; gi = pairs(pic, 2); end
I = [];
try
    B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];
    Cv = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, ds)), 'T'); keepT = true(height(Cv.T), 1);
    if strcmp(ds, 'comp_back100'), K_ = load(fullfile(CACHE, sprintf('bk_%s_%s.mat', M, ds)), 'AL8'); keepT = K_.AL8(Cv.T.trial) == bk; end
    zz = Cv.T.z(R.trialStim == gi & keepT);
    if ~isempty(zz)
        f = sprintf('%s_stims%smonkey%s%s%s%s%03d.bmp', B, filesep, M, filesep, ds, filesep, mode(zz));
        if isfile(f), I = imread(f); if size(I, 3) == 1, I = repmat(I, 1, 1, 3); end, end
    end
catch
end
end

function [m, lo, hi, xc] = prof(v, sid, Wb, sel, x, edges, mn)
xc = (edges(1:end - 1) + edges(2:end)) / 2; nb = numel(xc); m = nan(1, nb); lo = m; hi = m;
bi = discretize(x, edges); ok = sel & isfinite(bi) & isfinite(v);
if ~any(ok), return; end
nS = max(sid);
SM = accumarray([sid(ok) bi(ok)], v(ok), [nS nb], @mean, NaN);
for b = 1:nb
    f = isfinite(SM(:, b)); if nnz(f) < mn, continue; end
    m(b) = mean(SM(f, b));
    if ~isempty(Wb), w = Wb(f, :); bb = (SM(f, b)' * w) ./ max(sum(w, 1), eps); lo(b) = prctile(bb, 2.5); hi(b) = prctile(bb, 97.5); end
end
end

function [m, ci, bb, n] = smean(v, sid, Wb, sel)
m = NaN; ci = [NaN NaN]; bb = []; n = 0; ok = sel & isfinite(v); if ~any(ok), return; end
nS = max(sid); s = accumarray(sid(ok), v(ok), [nS 1], @mean, NaN); f = isfinite(s); n = nnz(f);
m = mean(s(f)); if isempty(Wb), return; end
w = Wb(f, :); bb = (s(f)' * w) ./ max(sum(w, 1), eps); ci = prctile(bb, [2.5 97.5]);
end

function W = bootw(n, NB)
W = zeros(n, NB); for b = 1:NB, W(:, b) = accumarray(randi(n, n, 1), 1, [n 1]); end
end

function [r2a, r2r] = cvr2(q, sid, xb)
rs = RandStream('mt19937ar', 'Seed', 7); us = unique(sid); ra = nan(50, 1); rr = ra;
ea = discretize(q.dT, 0:xb:30); er = discretize(q.u, 0:0.1:1);
for it = 1:50
    tr = ismember(sid, us(rs.randperm(numel(us), floor(numel(us) / 2)))); te = ~tr;
    ya = pred(q.v, ea, tr); yr = pred(q.v, er, tr);
    k = te & isfinite(ya) & isfinite(yr); y = q.v(k); sst = sum((y - mean(y)) .^ 2);
    ra(it) = 1 - sum((y - ya(k)) .^ 2) / sst; rr(it) = 1 - sum((y - yr(k)) .^ 2) / sst;
end
r2a = mean(ra); r2r = mean(rr);
end

function yp = pred(v, bi, tr)
yp = nan(size(v)); ok = tr & isfinite(bi); if ~any(ok), return; end
mb = accumarray(bi(ok), v(ok), [max(bi) 1], @mean, NaN); f = isfinite(bi); yp(f) = mb(bi(f));
end

function c = divmap(c1, c2)
n = 128; t = linspace(0, 1, n)';
c = [(1 - t) .* c1 + t .* [1 1 1]; (1 - t) .* [1 1 1] + t .* c2];
end

function band(ax, x, m, lo, hi, col, lw)
ok = isfinite(m); if ~any(ok), return; end
d = diff([0 ok 0]); st = find(d == 1); en = find(d == -1) - 1;
for r = 1:numel(st)
    k = st(r):en(r); okc = k(isfinite(lo(k)));
    if numel(okc) > 1, fill(ax, [x(okc) fliplr(x(okc))], [lo(okc) fliplr(hi(okc))], col, 'EdgeColor', 'none', 'FaceAlpha', 0.2); end
    plot(ax, x(k), m(k), '-', 'Color', col, 'LineWidth', lw);
end
end

function fmt(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.5, 'TickLength', [0.02 0.02]);
end

function G = across_geom(Y, M, CACHE, OUT)
% per row: angle closest-T / RF centre / closest-D (deg); does T block the straight path to the closest
% D point (crossT), does D block the path to the closest T point (crossD). T = crocodile. Loops over data sets.
G.ang = nan(height(Y), 1); G.crossT = false(height(Y), 1); G.crossD = false(height(Y), 1);
G.axB = false(height(Y), 1); G.axOT = G.axB; G.axOD = G.axB;
tt = linspace(0.03, 0.97, 30);
for ds_ = unique(Y.ds)'
ds = char(ds_); inD = Y.ds == ds_;
Dk = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = Dk.Dk; s = Dk.site; keep = find(s.snr >= -inf & ~s.noisy);
R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim'); st = R.stim;
key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
i2 = find(st.fg == 2); i1 = find(st.fg == 1); [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
for p = unique(Y.pic(inD))'
    g1 = pairs(p, 1); cP = st.cls(g1); cS = 3 - cP;
    pP = st.aP(g1) * Dk.TPL(cP).w(:) + st.bP(g1);
    if st.refl(g1), pS = st.aS(g1) * conj(Dk.TPL(cS).w(:)) + st.bS(g1); else, pS = st.aS(g1) * Dk.TPL(cS).w(:) + st.bS(g1); end
    if cP == 1, pC = pP; pM = pS; else, pC = pS; pM = pP; end
    r_ = find(inD & Y.pic == p); z = s.c(keep(Y.site(r_)));
    [~, nC] = near_pt(z, pC); [~, nM] = near_pt(z, pM);
    G.ang(r_) = abs(angle((nM - z) ./ (nC - z))) * 180 / pi;
    sg = z + (nM - z) .* tt; G.crossT(r_) = any(reshape(inpolygon(real(sg(:)), imag(sg(:)), real(pC), imag(pC)), size(sg)), 2);
    sg = z + (nC - z) .* tt; G.crossD(r_) = any(reshape(inpolygon(real(sg(:)), imag(sg(:)), real(pM), imag(pM)), size(sg)), 2);
    ca = axclass(z, pC, pM, nC, nM);                                % arms from the crossing of the two axis lines
    G.axB(r_) = ca == 3; G.axOT(r_) = ca == 1; G.axOD(r_) = ca == 5;
end
end
end

function cls = axclass(z, pT, pD, nT, nD)
% Animals as lines, like the lines stimuli (2026-12-04). Each animal = its long axis (principal axis of the
% filled outline) over its own extent. The two axis lines cross at V; each axis is cut at V into arms that
% start at V (one arm when V lies beyond the animal or within 20% of its length from an end, two arms when
% the other animal's line runs through it). Around V the arms split the plane into sectors:
%   T arm | D arm, sector < 180 deg  -> 3 between, if the RF projects within both arms' lengths
%   T arm | D arm, sector >= 180 deg -> 1 outer side of T if it projects onto the T arm within its length
%                                       (5 outer side of D for the D arm; both -> the nearer animal; else 0)
%   T arm | T arm (D line crosses T) -> 1 outer side of T if it projects onto a T arm within its length
% Nearly parallel axes (< 10 deg): side tests (between = between the two lines, alongside both).
% nT, nD = closest outline points (used only to break ties by distance).
cls = zeros(numel(z), 1);
[cT, uT] = paxis(pT); [cD, uD] = paxis(pD);
aT = real(conj(uT) * (pT(:) - cT)); aD = real(conj(uD) * (pD(:) - cD));
nearT = abs(z - nT) < abs(z - nD);
sn = imag(conj(uT) * uD);
if abs(sn) < sind(10)
    sT = sign(imag(conj(uT) * (z - cT))) * sign(imag(conj(uT) * (cD - cT)));
    sD = sign(imag(conj(uD) * (z - cD))) * sign(imag(conj(uD) * (cT - cD)));
    pzT = real(conj(uT) * (z - cT)); pzD = real(conj(uD) * (z - cD));
    alT = pzT >= min(aT) & pzT <= max(aT); alD = pzD >= min(aD) & pzD <= max(aD);
    cls(sT > 0 & sD > 0 & alT & alD) = 3; cls(sT < 0 & alT) = 1; cls(sD < 0 & alD) = 5;
    return
end
A = [real(uT) -real(uD); imag(uT) -imag(uD)]; tr = A \ [real(cD - cT); imag(cD - cT)];
V = cT + tr(1) * uT;
arm = zeros(0, 3);                                       % [angle, length, who (1 T, 2 D)]
for w = 1:2
    if w == 1, u = uT; a = aT; tv = tr(1); else, u = uD; a = aD; tv = tr(2); end
    L = max(a) - min(a); hi = max(a) - tv; lo = tv - min(a);
    if hi > 0.2 * L, arm(end + 1, :) = [angle(u), hi, w]; end %#ok<AGROW>
    if lo > 0.2 * L, arm(end + 1, :) = [angle(-u), lo, w]; end %#ok<AGROW>
end
arm = sortrows(arm, 1); nA = size(arm, 1);
phi = angle(z - V);
for i = 1:numel(z)
    k = find(arm(:, 1) <= phi(i), 1, 'last'); if isempty(k), k = nA; end   % arm before (ccw) the RF
    kn = mod(k, nA) + 1;                                                     % arm after
    wd = mod(arm(kn, 1) - arm(k, 1), 2 * pi); if nA == 1, wd = 2 * pi; end
    pr = @(j) real(exp(-1i * arm(j, 1)) * (z(i) - V));                      % projection on arm j
    inA = @(j) pr(j) >= 0 && pr(j) <= arm(j, 2);
    if arm(k, 3) ~= arm(kn, 3)
        if wd < pi
            if pr(k) <= arm(k, 2) && pr(kn) <= arm(kn, 2), cls(i) = 3; end
        else
            jT = [k kn]; jT = jT(arm(jT, 3) == 1); jD = [k kn]; jD = jD(arm(jD, 3) == 2);
            oT = inA(jT); oD = inA(jD);
            if oT && oD, if nearT(i), cls(i) = 1; else, cls(i) = 5; end
            elseif oT, cls(i) = 1; elseif oD, cls(i) = 5; end
        end
    elseif inA(k) || inA(kn)
        cls(i) = 1 + 4 * (arm(k, 3) == 2);
    end
end
end

function [sd, along] = axside(z, poly, other)
% animal as a line: principal axis of the filled outline. sd = +1 when z lies on the same side of that line
% as the CLOSEST point of the other animal (local reference, 2026-12-04: a majority-side reference failed
% when the other animal straddles the line, e.g. animals end to end), -1 on the far side; along = projection
% of z on the axis within the animal's own extent (outline projected on the axis)
[c, u] = paxis(poly);
side = @(p) sign(imag(conj(u) * (p - c)));
refAll = sign(median(imag(conj(u) * (other(:) - c)))); if refAll == 0, refAll = 1; end
[~, nO] = near_pt(z, other); ref = side(nO); ref(ref == 0) = refAll;
sd = side(z) .* ref;
a = real(conj(u) * (poly(:) - c)); az = real(conj(u) * (z - c));
along = az >= min(a) & az <= max(a);
end

function [c, u] = paxis(poly)
% centroid and long-axis direction of the filled polygon (grid sample)
x = real(poly(:)); y = imag(poly(:)); st = max(range(x), range(y)) / 150;
[gx, gy] = meshgrid(min(x):st:max(x), min(y):st:max(y)); in_ = inpolygon(gx, gy, x, y);
P = [gx(in_) gy(in_)]; c0 = mean(P, 1); [V, E] = eig(cov(P)); [~, i] = max(diag(E));
c = c0(1) + 1i * c0(2); u = V(1, i) + 1i * V(2, i);
end

function [d, q] = near_pt(p, poly)
a = poly(:); b = a([2:end 1]); ab = b - a; L2 = abs(ab) .^ 2; L2(L2 == 0) = eps;
d = inf(numel(p), 1); q = complex(nan(numel(p), 1));
for s = 1:numel(a)
    t = real((p - a(s)) .* conj(ab(s))) / L2(s); t = min(max(t, 0), 1);
    c = a(s) + t * ab(s); dd = abs(p - c); u = dd < d; d(u) = dd(u); q(u) = c(u);
end
end
