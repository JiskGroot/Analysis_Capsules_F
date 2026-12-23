%% chim_spread.m
% Does attention spread differently over intact animals and chimeras?
% Idea (Jisk, 2026-12-11): a natural animal matches a stored template, so
% attention could enhance the whole object at once; a chimera has no
% template, so attention should start at the cue and reach the far end
% (across the junction to the other animal's half) later.
%
% Data: comp_half and back_grid_half_NEW1, where chimeras were interleaved
% 50/50 with intact animals (same sessions, scenes, RFs, placement rules).
%   Observations from gA_attention.m GROUP = 'H' (results/dataset_pooling/gH/
%   gH[_V4]_<M>.mat): one site x one layout, RF centre on one object only and
%   the RF disc not reaching the other object; m = response with that object
%   attended - response with the other object attended (same picture).
%   Distance = geodesic distance inside the object from the start cue s
%   (the shared junction point of the two objects), in degrees
%   (template units x layout scale / px per deg) and as a fraction of the
%   longest path from s.
% Chimera templates (temp_figs_half.mat, coordinates = pixels of the
% chimera bitmaps): class 1 = crocodile front + monkey hind legs, junction at
% template x = 295; class 2 = monkey front + crocodile tail, junction at x = 325.
%   Cue 1 lies on the crocodile part, cue 2 on the monkey part. An RF is
%   "across the junction" when it lies on the other part than the cue.
%
% Figure (results/dataset_pooling/gH/chim_spread_<M>.png), rows V1, V4:
%   a/b  T - D heatmaps, distance from the cue (sliding DWIN-deg window, step
%        DSTEP) x time (SMOOTH-bin running mean), intact | chimera
%   c/d  the same, each row divided by its 300-500 ms level (timing only;
%        rows whose late level is not above 0 are left grey)
%   e    onset (time to half of the 300-500 ms level) for near / mid / far
%        thirds of the distance range (tertiles of all observations of that
%        monkey and area), intact vs chimera, 95% CI from a site bootstrap
%   Statistic: (far - near onset, chimera) - (far - near onset, intact),
%   site bootstrap (sites resampled once and used for both conditions).
% Figaro V1 channels with broken RF fits (FBAD_V1, see animals_gap.m) are left out.
% Inputs (workspace, optional): MONKEYS, DWIN (deg, 2), DSTEP (0.5), DMAX (12),
%   SMOOTH (bins, 5 = 50 ms), MINS (min sites per cell, 8), NBOOT (1000)

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('DWIN', 'var'), DWIN = 2; end
if ~exist('DSTEP', 'var'), DSTEP = 0.5; end
if ~exist('DMAX', 'var'), DMAX = 12; end
if ~exist('SMOOTH', 'var'), SMOOTH = 5; end
if ~exist('MINS', 'var'), MINS = 8; end
if ~exist('NBOOT', 'var'), NBOOT = 1000; end
OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling\gH';
FBAD_V1 = [20 24 27 30 31 32 35 37 39 40 45 46 47 48 51 52 53 54 55 56 60 61 62 63 64];
JX = [295 325];                                 % junction, template x (class 1, class 2)
AREAS = {'', 'V1'; '_V4', 'V4'};
dctr = DWIN / 2:DSTEP:DMAX - DWIN / 2;
CM = diverging_map(); CN = [1 1 1; parula(255)];
CI_ = [0.35 0.35 0.35]; CC_ = [0.80 0.40 0.10];

for M = MONKEYS
    fig = figure('Units', 'centimeters', 'Position', [1 1 37.5 17], 'Color', 'w', 'Visible', 'off');
    fid = fopen(fullfile(OUT, sprintf('chim_spread_stats_%s.txt', M)), 'w');
    fprintf(fid, 'chim_spread, monkey %s. T - D (normMUA), sites pooled over comp_half and back_grid_half_NEW1 (same sessions).\n', M);
    fprintf(fid, 'Distance window %g deg (step %g), time smoothing %d x 10 ms, min %d sites per cell; onset = first time (> 0 ms) the\n', DWIN, DSTEP, SMOOTH, MINS);
    fprintf(fid, 'site-mean curve reaches half its 300-500 ms level for 3 bins; 95%% CI and P from %d site bootstraps.\n', NBOOT);
    for a = 1:size(AREAS, 1)
        f = fullfile(OUT, sprintf('gH%s_%s.mat', AREAS{a, 1}, M));
        if ~isfile(f), fprintf('%s missing\n', f); continue; end
        D = load(f); O = D.O; TC = D.TC; tb = D.tbin(:)';
        keep = true(numel(O.m), 1);
        if M == 'F' && a == 1, keep = ~ismember(O.ch, FBAD_V1); fprintf(fid, '\n%d V1 observations of broken-RF channels removed\n', sum(~keep)); end
        dAll = O.d .* O.sc ./ D.ppd(O.ds)';
        fprintf(fid, '%d observations without a finite geodesic distance (RF centre off the template raster) removed\n', sum(keep & ~isfinite(dAll)));
        keep = keep & isfinite(dAll);
        O = structfun(@(v) v(keep, :), O, 'UniformOutput', false); TC = TC(keep, :);
        TCs = movmean(TC, SMOOTH, 2);
        chim = O.ds >= 3;
        dDeg = O.d .* O.sc ./ D.ppd(O.ds)';
        partRF = 1 + (real(O.w) <= JX(O.cls)');        % 1 crocodile part (x > junction), 2 monkey part
        across = chim & partRF ~= O.cue;                % cue 1 lies on the crocodile part, cue 2 on the monkey part
        [uch, ~, sid] = unique(O.ch); nCh = numel(uch);
        fprintf(fid, '\n== %s: %d observations (%d intact, %d chimera, of which %d across the junction), %d sites\n', ...
            AREAS{a, 2}, numel(O.m), sum(~chim), sum(chim), sum(across), nCh);
        % heatmaps
        H = cell(1, 2); HN = H;
        for s = 1:2
            if s == 1, sel = ~chim; else, sel = chim; end
            H{s} = nan(numel(dctr), numel(tb));
            for q = 1:numel(dctr)
                r = sel & abs(dDeg - dctr(q)) <= DWIN / 2;
                [v, n] = site_mean(TCs(r, :), sid(r), nCh);
                if n >= MINS, H{s}(q, :) = v; end
            end
            lv = mean(H{s}(:, tb >= 300 & tb <= 500), 2);
            HN{s} = H{s} ./ lv; HN{s}(~(lv > 0), :) = NaN;
        end
        cl = prctile(abs([H{1}(:); H{2}(:)]), 99); cl = max(cl, eps);
        nm = {'intact', 'chimera'};
        y0 = 10.2 - (a - 1) * 8;
        for s = 1:4
            ax = axes(fig, 'Units', 'centimeters', 'Position', [1.6 + (s - 1) * 6.6 + (s > 2) * 0.9, y0, 5.2, 5.4]);
            if s <= 2, Z = H{s}; else, Z = HN{s - 2}; end
            imagesc(ax, tb, dctr, Z, 'AlphaData', isfinite(Z)); set(ax, 'YDir', 'normal', 'Color', [0.85 0.85 0.85]); hold(ax, 'on');
            if s <= 2, colormap(ax, CM); clim(ax, [-cl cl]); ttl = sprintf('%s %s, T - D', AREAS{a, 2}, nm{s});
            else, colormap(ax, CN); clim(ax, [0 1.2]); ttl = sprintf('%s %s, scaled to 300-500 ms', AREAS{a, 2}, nm{s - 2});
                contour(ax, tb, dctr, Z, [0.5 0.5], 'k-', 'LineWidth', 1);
            end
            xline(ax, 0, 'k:'); xlim(ax, [-50 500]); ylim(ax, [0 DMAX]);
            title(ax, ttl, 'FontSize', 8, 'FontWeight', 'normal');
            xlabel(ax, 'Time (ms)'); if s == 1 || s == 3, ylabel(ax, 'Distance from cue (deg)'); end
            set(ax, 'FontName', 'Arial', 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
            if s == 2 || s == 4
                cb = colorbar(ax, 'Units', 'centimeters', 'Position', [ax.Position(1) + 5.35, y0, 0.25, 5.4]); cb.FontSize = 6;
                if s == 2, cb.Label.String = 'T - D (normMUA)'; else, cb.Label.String = 'fraction of 300-500 ms'; end
            end
        end
        % onsets per distance tertile, site bootstrap
        tq = prctile(dDeg, [100/3 200/3]); grpD = 1 + (dDeg > tq(1)) + (dDeg > tq(2));
        est = nan(2, 3); bt = nan(NBOOT, 2, 3); lvl = est;
        rng(5);
        W = randi(nCh, nCh, NBOOT);
        for s = 1:2
            if s == 1, sel = ~chim; else, sel = chim; end
            for g = 1:3
                r = sel & grpD == g;
                SM = site_matrix(TCs(r, :), sid(r), nCh);       % nCh x time, NaN where no data
                has = all(isfinite(SM), 2);
                est(s, g) = onset(mean(SM(has, :), 1), tb); lvl(s, g) = mean(mean(SM(has, tb >= 300 & tb <= 500)));
                for b = 1:NBOOT
                    w = W(:, b); w = w(has(w));
                    bt(b, s, g) = onset(mean(SM(w, :), 1), tb);
                end
            end
        end
        ax = axes(fig, 'Units', 'centimeters', 'Position', [31.4, y0, 5.2, 5.4]); hold(ax, 'on');
        gx = [mean(dDeg(grpD == 1)) mean(dDeg(grpD == 2)) mean(dDeg(grpD == 3))];
        cs = [CI_; CC_];
        for s = 1:2
            ci = squeeze(prctile(bt(:, s, :), [2.5 97.5]));
            off = (s - 1.5) * 0.15;
            for g = 1:3, plot(ax, [1 1] * gx(g) + off, ci(:, g), '-', 'Color', cs(s, :), 'LineWidth', 1); end
            plot(ax, gx + off, est(s, :), '-o', 'Color', cs(s, :), 'MarkerFaceColor', cs(s, :), 'MarkerSize', 4, 'LineWidth', 1.4, 'DisplayName', nm{s});
        end
        h = findobj(ax, 'Type', 'line', '-and', 'Marker', 'o'); legend(ax, flipud(h), 'Location', 'northwest', 'Box', 'off', 'FontSize', 7);
        xlabel(ax, 'Distance from cue (deg)'); ylabel(ax, 'Onset (ms, half of 300-500 ms level)');
        title(ax, sprintf('%s onset by distance', AREAS{a, 2}), 'FontSize', 8, 'FontWeight', 'normal');
        xlim(ax, [0 DMAX]); ylim(ax, [0 400]);
        set(ax, 'FontName', 'Arial', 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
        dI = bt(:, 1, 3) - bt(:, 1, 1); dC = bt(:, 2, 3) - bt(:, 2, 1); dd = dC - dI;
        ok = isfinite(dd);
        pv = 2 * min(mean(dd(ok) <= 0), mean(dd(ok) >= 0));
        text(ax, DMAX * 0.98, 8, sprintf('far - near: intact %+.0f, chimera %+.0f ms\ndifference %+.0f ms, P %.3f', ...
            est(1, 3) - est(1, 1), est(2, 3) - est(2, 1), (est(2, 3) - est(2, 1)) - (est(1, 3) - est(1, 1)), pv), 'FontSize', 6.5, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
        fprintf(fid, '  distance thirds (deg): <= %.1f | %.1f-%.1f | > %.1f (means %.1f %.1f %.1f)\n', tq(1), tq(1), tq(2), tq(2), gx);
        for s = 1:2
            ci = squeeze(prctile(bt(:, s, :), [2.5 97.5]));
            fprintf(fid, '  %-8s onset near %.0f [%.0f %.0f], mid %.0f [%.0f %.0f], far %.0f [%.0f %.0f] ms; 300-500 ms T-D %.3f %.3f %.3f\n', ...
                nm{s}, est(s, 1), ci(:, 1), est(s, 2), ci(:, 2), est(s, 3), ci(:, 3), lvl(s, :));
        end
        fprintf(fid, '  far - near: intact %+.0f [%.0f %.0f], chimera %+.0f [%.0f %.0f]; chimera - intact %+.0f [%.0f %.0f] ms, P %.3f (%d of %d draws defined)\n', ...
            est(1, 3) - est(1, 1), prctile(dI, [2.5 97.5]), est(2, 3) - est(2, 1), prctile(dC, [2.5 97.5]), ...
            (est(2, 3) - est(2, 1)) - (est(1, 3) - est(1, 1)), prctile(dd(ok), [2.5 97.5]), pv, sum(ok), NBOOT);
        % chimera: RFs on the cue's part vs across the junction, same distance tertile
        for g = 2:3
            r1 = chim & ~across & grpD == g; r2 = across & grpD == g;
            [v1, n1] = site_mean(TCs(r1, :), sid(r1), nCh); [v2, n2] = site_mean(TCs(r2, :), sid(r2), nCh);
            fprintf(fid, '  chimera, distance third %d: cue part onset %.0f ms (%d sites, late %.3f) | across junction %.0f ms (%d sites, late %.3f)\n', ...
                g, onset(v1, tb), n1, mean(v1(tb >= 300 & tb <= 500)), onset(v2, tb), n2, mean(v2(tb >= 300 & tb <= 500)));
        end
        annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [0.1, y0 + 5.6, 3, 0.8], 'String', AREAS{a, 2}, ...
            'EdgeColor', 'none', 'FontSize', 11, 'FontWeight', 'bold', 'FontName', 'Arial');
    end
    fclose(fid);
    annotation(fig, 'textbox', [0 0.955 1 0.045], 'String', sprintf('Monkey %s: attention spread over intact animals vs chimeras (comp\\_half + grid\\_half, same sessions)', M), ...
        'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontSize', 11, 'FontWeight', 'bold', 'FontName', 'Arial');
    exportgraphics(fig, fullfile(OUT, sprintf('chim_spread_%s.png', M)), 'Resolution', 200); close(fig);
    fprintf('done %s\n', M);
end

function [v, n] = site_mean(X, sid, nCh)
% mean over sites of each site's mean over its observations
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
above = v >= lv / 2 & tb > 0;
k = find(above & [above(2:end) false] & [above(3:end) false false], 1);
if ~isempty(k), t = tb(k); end
end

function c = diverging_map()
n = 128; b = [0.20 0.40 0.75]; r = [0.80 0.25 0.20]; w = [1 1 1];
c = [interp1([0 1], [b; w], linspace(0, 1, n)); interp1([0 1], [w; r], linspace(0, 1, n))];
end
