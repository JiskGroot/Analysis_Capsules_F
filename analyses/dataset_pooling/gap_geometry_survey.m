%% gap_geometry_survey.m
% How far apart are the two animals, and how are they arranged, in every
% animal dataset with processed data? Per picture (fg 2 = P animal target):
%   gap    = shortest outline-to-outline distance between the animals (deg; 0 = touching/overlap)
%   cdist  = centroid distance (deg); sizeP / sizeS = sqrt(area) (deg)
%   dirS   = direction of the other animal's centroid in the target animal's
%            template frame (deg; 0 = template +x)
%   relRot = rotation of the other animal relative to the target (deg)
%   ecc    = eccentricity of the target centroid (deg)
% Figure per monkey: one row per dataset, three example pictures (closest,
% median, farthest pair; target green, other animal purple, black bar =
% shortest gap), gap histogram, direction of the other animal.
%
% Output: results/dataset_pooling/gap/survey/
%   survey_<M>.png/.pdf, survey_layouts.mat (table LAY), survey_log.txt

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
FIG = fullfile(OUT, 'gap', 'survey'); if ~isfolder(FIG), mkdir(FIG); end
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
SETS = {'comp_nat', 'comp4', 'comp_text', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
BGL = {'grey', 'grey (silhouette)', 'grey (texture)', 'grey', 'city / jungle', 'city / jungle', 'city', 'city'};
FOLD.N = containers.Map(SETS, {'comp_nat', 'comp4', 'comp_text', '9pos_nat', 'comp_back100', 'comp_half', 'back_grid', 'back_grid_half_NEW'});
FOLD.F = FOLD.N;
PPD.N = containers.Map(SETS, {25.86, 25.86, 25.86, 22.85, 25.86, 28.93, 22.85, 25.62});
PPD.F = containers.Map(SETS, {22.85, 22.85, 22.85, 22.85, 22.85, 22.85, 22.85, 25.62});
CT = [0.18 0.55 0.34]; CD = [0.48 0.27 0.62];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
diary(fullfile(FIG, 'survey_log.txt')); diary on
fprintf('\n==== gap_geometry_survey %s ====\n', datestr(now));
LAY = table();
for M = 'NF'
    fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 30 3.6 * numel(SETS) + 1.5], 'Color', 'w');
    H = 3.6 * numel(SETS) + 1.5;
    for k = 1:numel(SETS)
        ds = SETS{k};
        fc = fullfile(OUT, sprintf('cov_%s_%s.mat', M, ds)); fr = fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds));
        if ~isfile(fc) || ~isfile(fr), fprintf('%s %s: no data\n', M, ds); continue; end
        C = load(fc, 'T', 'info'); R = load(fr, 'stim', 'trialStim'); st = R.stim; TPL = C.info.TPL; ppd = PPD.(M)(ds);
        n = accumarray(R.trialStim, 1, [height(st) 1]);
        gi = find(st.fg == 2 & n > 0); ng = numel(gi);
        L = table(repmat(string(M), ng, 1), repmat(string(ds), ng, 1), gi, nan(ng, 1), nan(ng, 1), nan(ng, 1), nan(ng, 1), ...
            nan(ng, 1), nan(ng, 1), nan(ng, 1), complex(nan(ng, 1)), complex(nan(ng, 1)), n(gi), 'VariableNames', ...
            {'M', 'ds', 'g', 'gap', 'cdist', 'sizeP', 'sizeS', 'dirS', 'relRot', 'ecc', 'qP', 'qS', 'nTr'});
        for i = 1:ng
            [pP, pS] = polys(st, gi(i), TPL);
            [d1, q1] = near_poly(pS, pP); [d2, q2] = near_poly(pP, pS);
            ov = any(inpolygon(real(pS), imag(pS), real(pP), imag(pP))) || any(inpolygon(real(pP), imag(pP), real(pS), imag(pS)));
            [m1, i1] = min(d1); [m2, i2] = min(d2);
            if m1 <= m2, L.qP(i) = q1(i1); L.qS(i) = pS(i1); else, L.qP(i) = pP(i2); L.qS(i) = q2(i2); end
            L.gap(i) = (~ov) * min(m1, m2) / ppd;
            [cxP, cyP] = centroid(polyshape(real(pP), imag(pP), 'Simplify', false)); [cxS, cyS] = centroid(polyshape(real(pS), imag(pS), 'Simplify', false));
            cP = cxP + 1i * cyP; cS = cxS + 1i * cyS;
            L.cdist(i) = abs(cS - cP) / ppd; L.ecc(i) = abs(cP) / ppd;
            L.sizeP(i) = sqrt(polyarea(real(pP), imag(pP))) / ppd; L.sizeS(i) = sqrt(polyarea(real(pS), imag(pS))) / ppd;
            L.dirS(i) = angle((cS - cP) / st.aP(gi(i))) * 180 / pi;
            L.relRot(i) = angle(st.aS(gi(i)) / st.aP(gi(i))) * 180 / pi;
        end
        LAY = [LAY; L]; %#ok<AGROW>
        q = quantile(L.gap, [0 .1 .25 .5 .75 .9 1]);
        fprintf('%s %-20s %4d pictures | gap min/10/25/50/75/90/max %.1f %.1f %.1f %.1f %.1f %.1f %.1f deg | centroid dist med %.1f | size P %.1f S %.1f | ecc %.1f | touching %d\n', ...
            M, ds, ng, q, median(L.cdist), median(L.sizeP), median(L.sizeS), median(L.ecc), sum(L.gap == 0));
        %% row: 3 example pictures + gap histogram + direction
        y0 = H - 1.2 - k * 3.6;
        [~, o] = sort(L.gap); pick = o([1 round(ng / 2) ng]); lab = {'closest', 'median', 'farthest'};
        fold = [B '_stims' filesep 'monkey' M filesep FOLD.(M)(ds) filesep];
        for e = 1:3
            ax = axes(fig, 'Units', 'centimeters', 'Position', [2.2 + (e - 1) * 4.2 y0 3.9 3.1]); hold(ax, 'on');
            i = pick(e); g = L.g(i); [pP, pS] = polys(st, g, TPL);
            zz = C.T.z(R.trialStim == g); I = [];
            if ~isempty(zz)
                f = sprintf('%s%03d.bmp', fold, mode(zz));
                if isfile(f), I = imread(f); if size(I, 3) == 1, I = repmat(I, 1, 1, 3); end, end
            end
            if ~isempty(I)
                hx = size(I, 2) / 2; hy = size(I, 1) / 2;
                image(ax, 'XData', (1:size(I, 2)) - hx, 'YData', hy - (1:size(I, 1)), 'CData', I);
            else
                hx = 512; hy = 384; patch(ax, [-hx hx hx -hx], [-hy -hy hy hy], [0.5 0.5 0.5], 'EdgeColor', 'none');
            end
            plot(ax, real([pP; pP(1)]), imag([pP; pP(1)]), '-', 'Color', CT, 'LineWidth', 1);
            plot(ax, real([pS; pS(1)]), imag([pS; pS(1)]), '-', 'Color', CD, 'LineWidth', 1);
            plot(ax, real([L.qP(i) L.qS(i)]), imag([L.qP(i) L.qS(i)]), 'k-', 'LineWidth', 1.5);
            plot(ax, 0, 0, '+', 'Color', [1 0.2 0.2], 'MarkerSize', 4);
            ap = [pP; pS; 0]; xr = [min(real(ap)) max(real(ap))]; yr = [min(imag(ap)) max(imag(ap))];
            mg = 0.1 * max(diff(xr), diff(yr)); w = max(diff(xr), diff(yr) * 3.9 / 3.1) / 2 + mg; cx = mean(xr); cy = mean(yr);
            axis(ax, 'equal'); xlim(ax, cx + [-w w]); ylim(ax, cy + [-w w] * 3.1 / 3.9); axis(ax, 'off');
            plot(ax, cx - w + mg * [1 1] + [0 2 * ppd], (cy - w * 3.1 / 3.9 + mg * 0.6) * [1 1], 'w-', 'LineWidth', 2);
            title(ax, sprintf('%s: gap %.1f\\circ', lab{e}, L.gap(i)), 'FontSize', 7, 'FontWeight', 'normal');
        end
        ax = axes(fig, 'Units', 'centimeters', 'Position', [15.4 y0 5.2 2.8]); hold(ax, 'on');
        histogram(ax, L.gap, 0:0.5:max(10, ceil(max(L.gap))), 'FaceColor', [0.4 0.4 0.4], 'EdgeColor', 'none');
        xline(ax, median(L.gap), 'k-', 'LineWidth', 1); set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7); xlim(ax, [0 14]);
        if k == numel(SETS), xlabel(ax, 'shortest gap between animals (deg)', 'FontSize', 8); end
        ylabel(ax, 'pictures', 'FontSize', 7);
        ax = polaraxes(fig, 'Units', 'centimeters', 'Position', [22.2 y0 2.9 2.9]);
        polarhistogram(ax, L.dirS * pi / 180, 16, 'FaceColor', CD, 'EdgeColor', 'none');
        set(ax, 'FontSize', 6, 'ThetaTickLabel', [], 'RTickLabel', []);
        ax = axes(fig, 'Units', 'centimeters', 'Position', [25.6 y0 3.6 2.8]); hold(ax, 'on');
        scatter(ax, L.cdist, L.gap, 6, [0.3 0.3 0.3], 'filled', 'MarkerFaceAlpha', 0.5);
        set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7); xlim(ax, [0 20]); ylim(ax, [0 14]);
        if k == numel(SETS), xlabel(ax, 'centroid distance (deg)', 'FontSize', 8); end
        annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [0.1 y0 + 0.6 2.1 2], 'EdgeColor', 'none', 'FontSize', 7, ...
            'String', sprintf('%s\n%s\n%d pictures', strrep(ds, '_', '\_'), BGL{k}, ng), 'VerticalAlignment', 'middle');
    end
    annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [1 H - 1.1 28 1], 'EdgeColor', 'none', 'FontSize', 8, 'String', ...
        sprintf(['Monkey %s. Green = target animal (P), purple = other animal; black bar = shortest gap; red + = fixation; white bar = 2 deg. ' ...
        'Polar plot: where the other animal sits around the target (target template frame). Right: gap vs centroid distance.'], M));
    exportgraphics(fig, fullfile(FIG, sprintf('survey_%s.png', M)), 'Resolution', 200);
    exportgraphics(fig, fullfile(FIG, sprintf('survey_%s.pdf', M)), 'ContentType', 'vector');
    close(fig);
end
save(fullfile(FIG, 'survey_layouts.mat'), 'LAY');
diary off

function [pP, pS] = polys(st, gi, TPL)
cP = st.cls(gi); cS = 3 - cP;
pP = st.aP(gi) * TPL(cP).w + st.bP(gi);
if st.refl(gi), pS = st.aS(gi) * conj(TPL(cS).w) + st.bS(gi); else, pS = st.aS(gi) * TPL(cS).w + st.bS(gi); end
pP = pP(:); pS = pS(:);
end

function [d, q] = near_poly(p, poly)
a = poly(:); b = a([2:end 1]); ab = b - a; L2 = abs(ab) .^ 2; L2(L2 == 0) = eps;
d = inf(numel(p), 1); q = complex(nan(numel(p), 1));
for s = 1:numel(a)
    t = real((p - a(s)) .* conj(ab(s))) / L2(s); t = min(max(t, 0), 1);
    c = a(s) + t * ab(s); dd = abs(p - c); u = dd < d;
    d(u) = dd(u); q(u) = c(u);
end
end
