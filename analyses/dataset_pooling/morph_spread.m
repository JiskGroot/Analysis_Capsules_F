%% morph_spread.m
% Does attention spread differently as the shapes become recognisable?
% Idea (Jisk, 2026-12-14), follow-up of chim_spread.m: if a recognisable
% animal acts as a template, attention should lift the whole object at once
% and the far - near onset difference should shrink from the abstract
% morphs (comp2, comp3) to the animal silhouettes (comp4). Under pure
% growth-cone tracing it is set by geometry (distance and width) only.
%
% Data: morph series of makle_randatab_shapes_compl.m, complexity levels
% 2-4 (Fourier contour morphs of crocodile and monkey; flat yellow / purple
% surfaces on grey; targeted RF on GC 2/4/6; N recorded 2022-04-22 .. 05-03,
% levels interleaved over days).
%   Observations from gA_attention.m GROUP = 'C' (results/dataset_pooling/gC/
%   gC[_V4]_<M>.mat): one site x one layout, RF centre on one object only and
%   the RF disc not reaching the other object; m = response with that object
%   attended - response with the other object attended (same picture).
%   Distance = geodesic distance inside the object from the shared start
%   cue s, in degrees (template units x layout scale / px per deg).
%   Local half-width = distance from the RF centre to the object's outline (deg).
%   Cue and GC points were hand-picked per level, so the GC label is NOT the
%   same body location across levels; all comparisons use measured geometry.
%
% Figures (results/dataset_pooling/gC/):
%   morph_heat_<M>.png     rows V1, V4: T - D heatmaps distance x time per level,
%                          and the same scaled to each row's 300-500 ms level
%   morph_summary_<M>.png  rows V1, V4: onset per distance third (thirds of all
%                          observations pooled over levels), far - near onset
%                          per level, late and early T - D per level, geometry
%                          per level (distance and local half-width)
%   morph_stats_<M>.txt
% Statistics: sites resampled (same draw for every level, sites are the same
%   channels), NBOOT draws; contrast comp4 - comp2 of far - near onset.
% Baseline: with ~30 layouts per level (F) the pre-stimulus T - D of a site x
%   layout is not 0, so by default (BASE = true) each observation's -100-0 ms
%   T - D is subtracted, and onsets are searched from 40 ms (visual latency).
% Completeness: late (300-500 ms) T - D of the far third / near third per
%   level (1 = the far end is as enhanced as the region near the cue).
% Inputs (workspace, optional): MONKEYS ('N'), DWIN (deg, 2), DSTEP (0.5),
%   DMAX (deg; default 97th percentile of the distances, per monkey),
%   SMOOTH (bins, 5), MINS (8), NBOOT (1000), BASE (true)

if ~exist('MONKEYS', 'var'), MONKEYS = 'N'; end
if ~exist('DWIN', 'var'), DWIN = 2; end
if ~exist('DSTEP', 'var'), DSTEP = 0.5; end
if ~exist('BASE', 'var'), BASE = true; end
DMAX_IN = []; if exist('DMAX', 'var'), DMAX_IN = DMAX; end
if ~exist('SMOOTH', 'var'), SMOOTH = 5; end
if ~exist('MINS', 'var'), MINS = 8; end
if ~exist('NBOOT', 'var'), NBOOT = 1000; end
OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling\gC';
FBAD_V1 = [20 24 27 30 31 32 35 37 39 40 45 46 47 48 51 52 53 54 55 56 60 61 62 63 64];
AREAS = {'', 'V1'; '_V4', 'V4'};
CM = diverging_map(); CN = [1 1 1; parula(255)];
LC = [0.62 0.70 0.86; 0.30 0.45 0.75; 0.08 0.16 0.45];      % level 2, 3, 4
NM = {'morph 2', 'morph 3', 'silhouette (4)'};

for M = MONKEYS
    % distance range: 97th percentile of the V1 distances of this monkey (unless DMAX given)
    if isempty(DMAX_IN)
        D0 = load(fullfile(OUT, sprintf('gC_%s.mat', M)), 'O', 'ppd');
        pp0 = D0.ppd; if M == 'F', pp0(:) = 22.85; end
        d0 = D0.O.d .* D0.O.sc ./ pp0(D0.O.ds)';
        DMAX = ceil(prctile(d0(isfinite(d0)), 97));
    else
        DMAX = DMAX_IN;
    end
    dctr = DWIN / 2:DSTEP:DMAX - DWIN / 2;
    figH = figure('Units', 'centimeters', 'Position', [1 1 40 17], 'Color', 'w', 'Visible', 'off');
    figS = figure('Units', 'centimeters', 'Position', [1 1 41 17], 'Color', 'w', 'Visible', 'off');
    fid = fopen(fullfile(OUT, sprintf('morph_stats_%s.txt', M)), 'w');
    fprintf(fid, 'morph_spread, monkey %s. T - D (normMUA), morph levels comp2 / comp3 / comp4.\n', M);
    fprintf(fid, 'Distance window %g deg (step %g), time smoothing %d x 10 ms, min %d sites per cell; onset = first time (>= 40 ms) the\n', DWIN, DSTEP, SMOOTH, MINS);
    fprintf(fid, 'site-mean curve reaches half its 300-500 ms level for 3 bins; 95%% CI and P from %d site bootstraps.\n', NBOOT);
    for a = 1:size(AREAS, 1)
        f = fullfile(OUT, sprintf('gC%s_%s.mat', AREAS{a, 1}, M));
        if ~isfile(f), fprintf('%s missing\n', f); continue; end
        D = load(f); O = D.O; TC = D.TC; tb = D.tbin(:)';
        ppd = D.ppd; if M == 'F', ppd(:) = 22.85; end
        keep = true(numel(O.m), 1);
        if M == 'F' && a == 1, keep = ~ismember(O.ch, FBAD_V1); end
        dAll = O.d .* O.sc ./ ppd(O.ds)';
        fprintf(fid, '\n%d observations without a finite geodesic distance removed\n', sum(keep & ~isfinite(dAll)));
        keep = keep & isfinite(dAll);
        O = structfun(@(v) v(keep, :), O, 'UniformOutput', false); TC = TC(keep, :);
        if BASE, TC = TC - mean(TC(:, tb < 0), 2); end
        TCs = movmean(TC, SMOOTH, 2);
        if a == 1, fprintf(fid, 'distance range 0-%g deg; baseline correction %d\n', DMAX, BASE); end
        lev = O.ds;                                   % 1 comp2, 2 comp3, 3 comp4
        dDeg = O.d .* O.sc ./ ppd(O.ds)';
        hw = O.edge .* O.sc ./ ppd(O.ds)';           % local half-width at the RF centre (deg)
        [uch, ~, sid] = unique(O.ch); nCh = numel(uch);
        fprintf(fid, '\n== %s: %d observations, %d sites\n', AREAS{a, 2}, numel(O.m), nCh);
        for L = 1:3
            r = lev == L;
            fprintf(fid, '  %-15s %5d obs, %3d sites, %3d layouts; distance median %.1f [IQR %.1f-%.1f] deg, half-width median %.2f [%.2f-%.2f] deg\n', ...
                NM{L}, sum(r), numel(unique(O.ch(r))), numel(unique(O.pair(r))), median(dDeg(r)), prctile(dDeg(r), [25 75]), median(hw(r)), prctile(hw(r), [25 75]));
        end

        %% heatmaps
        H = cell(1, 3); HN = H;
        for L = 1:3
            H{L} = nan(numel(dctr), numel(tb));
            for q = 1:numel(dctr)
                r = lev == L & abs(dDeg - dctr(q)) <= DWIN / 2;
                [v, n] = site_mean(TCs(r, :), sid(r), nCh);
                if n >= MINS, H{L}(q, :) = v; end
            end
            lv = mean(H{L}(:, tb >= 300 & tb <= 500), 2);
            HN{L} = H{L} ./ lv; HN{L}(~(lv > 0), :) = NaN;
        end
        cl = prctile(abs([H{1}(:); H{2}(:); H{3}(:)]), 99); cl = max(cl, eps);
        y0 = 10.2 - (a - 1) * 8;
        for s = 1:6
            ax = axes(figH, 'Units', 'centimeters', 'Position', [1.6 + (s - 1) * 6.25 + (s > 3) * 0.9, y0, 5.0, 5.4]);
            L = mod(s - 1, 3) + 1;
            if s <= 3, Z = H{L}; else, Z = HN{L}; end
            imagesc(ax, tb, dctr, Z, 'AlphaData', isfinite(Z)); set(ax, 'YDir', 'normal', 'Color', [0.85 0.85 0.85]); hold(ax, 'on');
            if s <= 3, colormap(ax, CM); clim(ax, [-cl cl]); ttl = sprintf('%s %s, T - D', AREAS{a, 2}, NM{L});
            else, colormap(ax, CN); clim(ax, [0 1.2]); ttl = sprintf('%s %s, scaled', AREAS{a, 2}, NM{L});
                contour(ax, tb, dctr, Z, [0.5 0.5], 'k-', 'LineWidth', 1);
            end
            xline(ax, 0, 'k:'); xlim(ax, [-50 500]); ylim(ax, [0 DMAX]);
            title(ax, ttl, 'FontSize', 8, 'FontWeight', 'normal');
            xlabel(ax, 'Time (ms)'); if s == 1 || s == 4, ylabel(ax, 'Distance from cue (deg)'); end
            set(ax, 'FontName', 'Arial', 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
            if s == 3 || s == 6
                cb = colorbar(ax, 'Units', 'centimeters', 'Position', [ax.Position(1) + 5.15, y0, 0.25, 5.4]); cb.FontSize = 6;
                if s == 3, cb.Label.String = 'T - D (normMUA)'; else, cb.Label.String = 'fraction of 300-500 ms'; end
            end
        end
        annotation(figH, 'textbox', 'Units', 'centimeters', 'Position', [0.1, y0 + 5.6, 3, 0.8], 'String', AREAS{a, 2}, ...
            'EdgeColor', 'none', 'FontSize', 11, 'FontWeight', 'bold', 'FontName', 'Arial');

        %% onsets per distance third (thirds of all observations), site bootstrap, same draws for all levels
        tq = prctile(dDeg, [100/3 200/3]); grpD = 1 + (dDeg > tq(1)) + (dDeg > tq(2));
        est = nan(3, 3); bt = nan(NBOOT, 3, 3); lvl = est; nS = est; gx = est; btLv = bt;
        late = nan(3, 1); early = late; btL = nan(NBOOT, 3); btE = btL;
        rng(5);
        W = randi(nCh, nCh, NBOOT);
        tL = tb >= 200 & tb <= 500; tE = tb >= 40 & tb <= 100;
        for L = 1:3
            for g = 1:3
                r = lev == L & grpD == g;
                SM = site_matrix(TCs(r, :), sid(r), nCh);
                has = all(isfinite(SM), 2); nS(L, g) = sum(has); gx(L, g) = mean(dDeg(r));
                est(L, g) = onset(mean(SM(has, :), 1), tb); lvl(L, g) = mean(mean(SM(has, tb >= 300 & tb <= 500)));
                lateSite = mean(SM(:, tb >= 300 & tb <= 500), 2);
                for b = 1:NBOOT
                    w = W(:, b); w = w(has(w));
                    bt(b, L, g) = onset(mean(SM(w, :), 1), tb);
                    btLv(b, L, g) = mean(lateSite(w));
                end
            end
            % late (200-500) and early (40-100) T - D from the unsmoothed time course, site means
            r = lev == L;
            SM = site_matrix(TC(r, :), sid(r), nCh); has = all(isfinite(SM), 2);
            vL = mean(SM(:, tL), 2); vE = mean(SM(:, tE), 2);
            late(L) = mean(vL(has)); early(L) = mean(vE(has));
            for b = 1:NBOOT
                w = W(:, b); w = w(has(w));
                btL(b, L) = mean(vL(w)); btE(b, L) = mean(vE(w));
            end
        end
        fn = squeeze(bt(:, :, 3) - bt(:, :, 1));     % NBOOT x level, far - near onset
        fprintf(fid, '  distance thirds (deg, all levels): <= %.1f | %.1f-%.1f | > %.1f\n', tq(1), tq(1), tq(2), tq(2));
        for L = 1:3
            ci = squeeze(prctile(bt(:, L, :), [2.5 97.5]));
            fnL = fn(:, L); okL = isfinite(fnL);
            fprintf(fid, '  %-15s onset near %.0f [%.0f %.0f], mid %.0f [%.0f %.0f], far %.0f [%.0f %.0f] ms (sites %d/%d/%d; mean dist %.1f/%.1f/%.1f); 300-500 T-D %.3f %.3f %.3f\n', ...
                NM{L}, est(L, 1), ci(:, 1), est(L, 2), ci(:, 2), est(L, 3), ci(:, 3), nS(L, :), gx(L, :), lvl(L, :));
            fprintf(fid, '  %-15s far - near %+.0f ms [%.0f %.0f] (%d of %d draws defined); late T-D %.3f [%.3f %.3f], early %.3f [%.3f %.3f]\n', '', ...
                est(L, 3) - est(L, 1), prctile(fnL(okL), [2.5 97.5]), sum(okL), NBOOT, late(L), prctile(btL(:, L), [2.5 97.5]), early(L), prctile(btE(:, L), [2.5 97.5]));
        end
        dd = fn(:, 3) - fn(:, 1); ok = isfinite(dd);
        pv = min(1, 2 * min(mean(dd(ok) < 0), mean(dd(ok) > 0)) + mean(dd(ok) == 0));
        dObs = (est(3, 3) - est(3, 1)) - (est(1, 3) - est(1, 1));
        fprintf(fid, '  far - near, silhouette - morph 2: %+.0f ms [%.0f %.0f], P %.3f (%d draws)\n', dObs, prctile(dd(ok), [2.5 97.5]), pv, sum(ok));
        dl = btL(:, 3) - btL(:, 1);
        fprintf(fid, '  late T-D, silhouette - morph 2: %+.3f [%.3f %.3f], P %.3f\n', late(3) - late(1), prctile(dl, [2.5 97.5]), 2 * min(mean(dl <= 0), mean(dl >= 0)));
        % completeness: far / near late level
        rat = lvl(:, 3) ./ lvl(:, 1); btR = btLv(:, :, 3) ./ btLv(:, :, 1);
        for L = 1:3
            fprintf(fid, '  %-15s far / near 300-500 ms T-D: %.2f [%.2f %.2f]\n', NM{L}, rat(L), prctile(btR(:, L), [2.5 97.5]));
        end
        dr = btR(:, 3) - btR(:, 1); pr = 2 * min(mean(dr <= 0), mean(dr >= 0));
        fprintf(fid, '  far / near, silhouette - morph 2: %+.2f [%.2f %.2f], P %.3f\n', rat(3) - rat(1), prctile(dr, [2.5 97.5]), pr);

        %% summary panels
        y0 = 10.2 - (a - 1) * 8;
        % a: onset by distance third per level
        ax = axes(figS, 'Units', 'centimeters', 'Position', [1.6, y0, 6, 5.4]); hold(ax, 'on');
        for L = 1:3
            ci = squeeze(prctile(bt(:, L, :), [2.5 97.5]));
            off = (L - 2) * 0.12;
            for g = 1:3, plot(ax, [1 1] * gx(L, g) + off, ci(:, g), '-', 'Color', LC(L, :), 'LineWidth', 1, 'HandleVisibility', 'off'); end
            plot(ax, gx(L, :) + off, est(L, :), '-o', 'Color', LC(L, :), 'MarkerFaceColor', LC(L, :), 'MarkerSize', 4, 'LineWidth', 1.4, 'DisplayName', NM{L});
        end
        legend(ax, 'Location', 'northwest', 'Box', 'off', 'FontSize', 7);
        xlabel(ax, 'Distance from cue (deg)'); ylabel(ax, 'Onset (ms, half of 300-500 ms level)');
        title(ax, sprintf('%s onset by distance', AREAS{a, 2}), 'FontSize', 8, 'FontWeight', 'normal');
        xlim(ax, [0 DMAX]); ylim(ax, [0 400]); set(ax, 'FontName', 'Arial', 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
        % b: far - near per level
        ax = axes(figS, 'Units', 'centimeters', 'Position', [9.0, y0, 4.5, 5.4]); hold(ax, 'on');
        for L = 1:3
            fnL = fn(:, L); ci = prctile(fnL(isfinite(fnL)), [2.5 97.5]);
            plot(ax, [L L], ci, '-', 'Color', LC(L, :), 'LineWidth', 1.2);
            plot(ax, L, est(L, 3) - est(L, 1), 'o', 'Color', LC(L, :), 'MarkerFaceColor', LC(L, :), 'MarkerSize', 5);
        end
        yline(ax, 0, 'Color', [.78 .78 .78]);
        set(ax, 'XTick', 1:3, 'XTickLabel', {'2', '3', '4'}, 'XLim', [0.5 3.5]);
        xlabel(ax, 'Complexity level'); ylabel(ax, 'Far - near onset (ms)');
        title(ax, sprintf('4 - 2: %+.0f ms, P %.3f', dObs, pv), 'FontSize', 8, 'FontWeight', 'normal');
        set(ax, 'FontName', 'Arial', 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
        % c: late and early T - D per level
        ax = axes(figS, 'Units', 'centimeters', 'Position', [15.0, y0, 4.5, 5.4]); hold(ax, 'on');
        for L = 1:3
            ci = prctile(btL(:, L), [2.5 97.5]); plot(ax, [L L], ci, '-', 'Color', LC(L, :), 'LineWidth', 1.2);
            plot(ax, L, late(L), 'o', 'Color', LC(L, :), 'MarkerFaceColor', LC(L, :), 'MarkerSize', 5);
            ci = prctile(btE(:, L), [2.5 97.5]); plot(ax, [L L] + 0.2, ci, '-', 'Color', [.6 .6 .6], 'LineWidth', 1);
            plot(ax, L + 0.2, early(L), 's', 'Color', [.6 .6 .6], 'MarkerFaceColor', 'w', 'MarkerSize', 4);
        end
        yline(ax, 0, 'Color', [.78 .78 .78]);
        set(ax, 'XTick', 1:3, 'XTickLabel', {'2', '3', '4'}, 'XLim', [0.5 3.7]);
        xlabel(ax, 'Complexity level'); ylabel(ax, 'T - D (filled 200-500, open 40-100 ms)');
        set(ax, 'FontName', 'Arial', 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
        % d: completeness, far / near late T - D
        ax = axes(figS, 'Units', 'centimeters', 'Position', [21.0, y0, 4.5, 5.4]); hold(ax, 'on');
        for L = 1:3
            ci = prctile(btR(:, L), [2.5 97.5]); plot(ax, [L L], ci, '-', 'Color', LC(L, :), 'LineWidth', 1.2);
            plot(ax, L, rat(L), 'o', 'Color', LC(L, :), 'MarkerFaceColor', LC(L, :), 'MarkerSize', 5);
        end
        yline(ax, 1, 'Color', [.78 .78 .78]);
        set(ax, 'XTick', 1:3, 'XTickLabel', {'2', '3', '4'}, 'XLim', [0.5 3.5]);
        xlabel(ax, 'Complexity level'); ylabel(ax, 'Far / near T - D (300-500 ms)');
        title(ax, sprintf('4 - 2: %+.2f, P %.3f', rat(3) - rat(1), pr), 'FontSize', 8, 'FontWeight', 'normal');
        set(ax, 'FontName', 'Arial', 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
        % e / f: geometry per level
        ed = {linspace(0, DMAX, 21), linspace(0, 2, 21)}; vv = {dDeg, hw}; xl = {'Distance from cue (deg)', 'Local half-width (deg)'};
        for p = 1:2
            ax = axes(figS, 'Units', 'centimeters', 'Position', [27.0 + (p - 1) * 7, y0, 5.6, 5.4]); hold(ax, 'on');
            for L = 1:3
                n = histcounts(vv{p}(lev == L), ed{p}, 'Normalization', 'probability');
                stairs(ax, ed{p}, [n n(end)], 'Color', LC(L, :), 'LineWidth', 1.3);
            end
            xlabel(ax, xl{p}); ylabel(ax, 'Fraction of observations');
            set(ax, 'FontName', 'Arial', 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
        end
        annotation(figS, 'textbox', 'Units', 'centimeters', 'Position', [0.1, y0 + 5.6, 3, 0.8], 'String', AREAS{a, 2}, ...
            'EdgeColor', 'none', 'FontSize', 11, 'FontWeight', 'bold', 'FontName', 'Arial');
    end
    fclose(fid);
    annotation(figH, 'textbox', [0 0.955 1 0.045], 'String', sprintf('Monkey %s: attention spread over the morph series (comp2, comp3, comp4)', M), ...
        'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontSize', 11, 'FontWeight', 'bold', 'FontName', 'Arial');
    annotation(figS, 'textbox', [0 0.955 1 0.045], 'String', sprintf('Monkey %s: morph series summary (site bootstrap 95%% CI)', M), ...
        'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontSize', 11, 'FontWeight', 'bold', 'FontName', 'Arial');
    exportgraphics(figH, fullfile(OUT, sprintf('morph_heat_%s.png', M)), 'Resolution', 200); close(figH);
    exportgraphics(figS, fullfile(OUT, sprintf('morph_summary_%s.png', M)), 'Resolution', 200); close(figS);
    fprintf('done %s\n', M);
end

function [v, n] = site_mean(X, sid, nCh)
SM = site_matrix(X, sid, nCh); has = all(isfinite(SM), 2);
n = sum(has); v = mean(SM(has, :), 1);
end

function SM = site_matrix(X, sid, nCh)
SM = nan(nCh, size(X, 2));
if isempty(X), return; end
cnt = accumarray(sid, 1, [nCh 1]);
S = sparse(sid, 1:numel(sid), 1, nCh, numel(sid)) * X;
SM(cnt > 0, :) = S(cnt > 0, :) ./ cnt(cnt > 0);
end

function t = onset(v, tb)
% first time after 0 ms where the curve reaches half of its 300-500 ms mean for 3 bins
t = NaN;
lv = mean(v(tb >= 300 & tb <= 500));
if ~(lv > 0), return; end
above = v >= lv / 2 & tb >= 40;
k = find(above & [above(2:end) false] & [above(3:end) false false], 1);
if ~isempty(k), t = tb(k); end
end

function c = diverging_map()
n = 128; b = [0.20 0.40 0.75]; r = [0.80 0.25 0.20]; w = [1 1 1];
c = [interp1([0 1], [b; w], linspace(0, 1, n)); interp1([0 1], [w; r], linspace(0, 1, n))];
end
