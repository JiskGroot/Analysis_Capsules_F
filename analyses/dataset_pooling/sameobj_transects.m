%% sameobj_transects.m
% Step 2 of the attentional-field analysis (after sameobj_field.m): lines
% (rays) through the example stimulus, from the centre of the target animal
% in NRAY directions; along each ray the late modulation (example target
% attended - other animal attended) as a function of distance, with every
% point labelled by the region it lies in (target / other animal / background).
% Then the drop-off per region: modulation vs signed distance from the
% target outline (negative = inside the target), pooled over rays.
%
% Points on a ray: observations (site x layout) of field_<pool>_<SEL>.mat in
% the example frame within BAND deg of the ray, at positive distance along it;
% binned along the ray (STEP deg). Values = site means per bin, N+F = mean of
% the monkeys. Region of a bin = region of the example pixel at the bin centre.
% Distances in degrees of the example picture (F bitmaps, 22.85 px/deg).
%
% Output: results/dataset_pooling/sameobj/field/
%   transects_<pool>_<SEL>.png/.pdf   rows V1/V4/IT: example with rays | ray
%                                     profiles | drop-off from the target outline per region
%   transects_<pool>_<SEL>.mat
%
% Inputs (workspace, optional): POOLS_RUN, SEL, NRAY (16), BAND (0.5 deg), STEP (0.5 deg), NBOOT

if ~exist('POOLS_RUN', 'var'), POOLS_RUN = {'grey', 'city', 'jungle'}; end
if ~exist('SEL', 'var'), SEL = 'lines'; end
if ~exist('NRAY', 'var'), NRAY = 16; end
if ~exist('BAND', 'var'), BAND = 0.5; end
if ~exist('STEP', 'var'), STEP = 0.5; end
if ~exist('NBOOT', 'var'), NBOOT = 1000; end
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
FIG = [ROOT 'results\dataset_pooling\sameobj\field'];
AREAS = {'V1', 'V4', 'IT'}; RGN = {'target', 'other animal', 'background'};
RC = [0.18 0.55 0.34; 0.48 0.27 0.62; 0.35 0.35 0.35];        % region colours: target green, other purple, background grey
OBJC = [0.85 0.55 0.10; 0.20 0.55 0.85];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
diary(fullfile(FIG, sprintf('transects_log_%s.txt', SEL))); diary on
fprintf('\n==== sameobj_transects %s  SEL %s  NRAY %d BAND %.2f STEP %.2f ====\n', datestr(now), SEL, NRAY, BAND, STEP);

for ip = 1:numel(POOLS_RUN)
    pool = POOLS_RUN{ip};
    S = load(fullfile(FIG, sprintf('field_%s_%s.mat', pool, SEL)), 'F', 'ex', 'MAPS', 'CL'); F = S.F; ex = S.ex; ppd = ex.ppd;
    F = F(~F.dropped, :);
    cT = ex.cP; sz = size(ex.objMask{1});
    [YY, XX] = ndgrid(1:sz(1), 1:sz(2));
    mT = ex.objMask{cT}; mD = ex.objMask{3 - cT};
    c0 = [mean(XX(mT)), mean(YY(mT))];                        % target centroid (crop px)
    % signed distance to the target / other outline for every obs (deg; negative inside)
    sdT = bwdist(mT) - bwdist(~mT); sdD = bwdist(mD) - bwdist(~mD);
    xi = min(max(round(F.x), 1), sz(2)); yi = min(max(round(F.y), 1), sz(1)); ii = sub2ind(sz, yi, xi);
    inC = F.x >= 1 & F.x <= sz(2) & F.y >= 1 & F.y <= sz(1);
    F.sdT = sdT(ii) / ppd; F.sdD = sdD(ii) / ppd; F.sdT(~inC) = NaN; F.sdD(~inC) = NaN;
    RG = 3 * ones(sz); RG(mT) = 1; RG(mD) = 2;
    th = (0:NRAY - 1)' * 360 / NRAY;
    % rays: the smoothed field (sameobj_field maps) sampled every STEP deg; NaN where < half coverage
    rmax = 0.5 * max(sz) / ppd; ctr = 0:STEP:rmax; nb = numel(ctr);
    PROF = nan(3, NRAY, nb); PRG = nan(NRAY, nb);              % area x ray x point; region of each point
    for r = 1:NRAY
        u = [cosd(th(r)), -sind(th(r))];                       % screen up = -row
        for b = 1:nb
            p = round(c0 + ctr(b) * ppd * u);
            if p(1) < 1 || p(1) > sz(2) || p(2) < 1 || p(2) > sz(1), continue; end
            PRG(r, b) = RG(p(2), p(1));
            for a = 1:3
                if S.MAPS{a}.w(p(2), p(1)) >= 0.5, PROF(a, r, b) = S.MAPS{a}.v(p(2), p(1)); end
            end
        end
    end
    %% drop-off per region: modulation vs signed distance to the target outline
    DE = -3:0.5:8; nd = numel(DE) - 1; dc = DE(1:end - 1) + 0.25;
    DROP = nan(3, 3, nd, 3); NS = zeros(3, 3, nd);           % area x region x bin x [mean lo hi]
    for a = 1:3
        for rg = 1:3
            for b = 1:nd
                q = F.area == a & F.rgn == rg & F.sdT >= DE(b) & F.sdT < DE(b + 1);
                [DROP(a, rg, b, 1), DROP(a, rg, b, 2), DROP(a, rg, b, 3), NS(a, rg, b)] = site_boot(F(q, :), NBOOT);
            end
        end
        fprintf('%s %s drop-off from the target outline (deg), N+F site means [95%% CI] (sites):\n', pool, AREAS{a});
        for rg = 1:3
            k = find(NS(a, rg, :) >= 5)';
            fprintf('  %-12s %s\n', RGN{rg}, strjoin(arrayfun(@(b) sprintf('%+.1f: %+.3f (%d)', dc(b), DROP(a, rg, b, 1), NS(a, rg, b)), k, 'UniformOutput', false), ', '));
        end
    end
    %% background only: modulation vs distance from the target outline, split by distance to the other animal
    SPL = [0 2; 2 Inf]; BG = nan(3, 2, nd, 3); NB = zeros(3, 2, nd);
    for a = 1:3
        for sp = 1:2
            for b = 1:nd
                q = F.area == a & F.rgn == 3 & F.sdT >= DE(b) & F.sdT < DE(b + 1) & F.sdD >= SPL(sp, 1) & F.sdD < SPL(sp, 2);
                [BG(a, sp, b, 1), BG(a, sp, b, 2), BG(a, sp, b, 3), NB(a, sp, b)] = site_boot(F(q, :), NBOOT);
            end
        end
    end
    %% figure
    W = 24; rh = 6; top = 1.2; H = 3 * rh + top + 0.8;
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 W H], 'Visible', 'off', 'DefaultAxesFontSize', 6.5);
    for a = 1:3
        y0 = H - top - a * rh + 0.9;
        % a: field map with rays
        ax = axes(fig, 'Units', 'centimeters', 'Position', [0.5, y0, 6.5, rh - 1.3]);
        mp = S.MAPS{a}; show_map(ax, ex, mp.v, mp.w, S.CL(a), OBJC, cT);
        for r = 1:NRAY
            u = [cosd(th(r)), -sind(th(r))]; L = 0.48 * max(sz);
            plot(ax, c0(1) + [0 L * u(1)], c0(2) + [0 L * u(2)], '-', 'Color', [0.15 0.15 0.15 0.5], 'LineWidth', 0.4);
        end
        xlim(ax, [1 sz(2)]); ylim(ax, [1 sz(1)]);
        ylabel(ax, AREAS{a}, 'FontWeight', 'bold', 'FontSize', 9);
        if a == 1, title(ax, 'Field + rays from target centre', 'FontWeight', 'normal', 'FontSize', 7.5); end
        % b: ray profiles, coloured by region along the ray
        ax = axes(fig, 'Units', 'centimeters', 'Position', [8.2, y0, 7, rh - 1.3]); hold(ax, 'on');
        for r = 1:NRAY
            v = squeeze(PROF(a, r, :))';
            for rg = 1:3                                        % line segments coloured by the region they cross
                vv = v; vv(PRG(r, :) ~= rg) = NaN;
                k = find(PRG(r, 1:end - 1) == rg & PRG(r, 2:end) ~= rg); vv(k + 1) = v(k + 1);   % close the segment at the border
                plot(ax, ctr, vv, '-', 'Color', [RC(rg, :) 0.75], 'LineWidth', 0.7);
            end
        end
        yline(ax, 0, '-', 'Color', [.78 .78 .78], 'LineWidth', 0.5);
        set(ax, 'TickDir', 'out', 'Box', 'off'); xlim(ax, [0 rmax]);
        xlabel(ax, 'distance along ray from target centre (deg)'); ylabel(ax, 'target - other attended');
        if a == 1, title(ax, 'Field along each ray (colour = region)', 'FontWeight', 'normal', 'FontSize', 7.5); end
        % c: drop-off per region
        ax = axes(fig, 'Units', 'centimeters', 'Position', [16.5, y0, 7, rh - 1.3]); hold(ax, 'on');
        hh = gobjects(1, 5);
        for rg = 1:3
            k = squeeze(NS(a, rg, :))' >= 5;
            m_ = squeeze(DROP(a, rg, :, 1))'; lo = squeeze(DROP(a, rg, :, 2))'; hi = squeeze(DROP(a, rg, :, 3))';
            m_(~k) = NaN; lo(~k) = NaN; hi(~k) = NaN;
            fill(ax, [dc(k) fliplr(dc(k))], [lo(k) fliplr(hi(k))], RC(rg, :), 'FaceAlpha', 0.15, 'EdgeColor', 'none');
            hh(rg) = plot(ax, dc, m_, 'o-', 'Color', RC(rg, :), 'MarkerFaceColor', RC(rg, :), 'MarkerSize', 3, 'LineWidth', 1);
        end
        LS = {'--', ':'};
        for sp = 1:2
            k = squeeze(NB(a, sp, :))' >= 5; m_ = squeeze(BG(a, sp, :, 1))'; m_(~k) = NaN;
            hh(3 + sp) = plot(ax, dc, m_, LS{sp}, 'Color', [0.1 0.1 0.1], 'LineWidth', 0.9);
        end
        xline(ax, 0, '-', 'Color', [.6 .6 .6], 'LineWidth', 0.5); yline(ax, 0, '-', 'Color', [.78 .78 .78], 'LineWidth', 0.5);
        set(ax, 'TickDir', 'out', 'Box', 'off'); xlim(ax, DE([1 end]));
        xlabel(ax, 'signed distance from target outline (deg; < 0 inside)'); ylabel(ax, 'target - other attended');
        if a == 1
            title(ax, 'Drop-off per region (site means, 95% CI)', 'FontWeight', 'normal', 'FontSize', 7.5);
            legend(ax, hh, {'target', 'other animal', 'background', 'bg, other < 2 deg', 'bg, other \geq 2 deg'}, 'Box', 'off', 'FontSize', 5.5, 'Location', 'northeast');
        end
    end
    PT = struct('grey', 'Grey background', 'city', 'City background', 'jungle', 'Jungle background');
    annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [0.3 H - 1.0 W - 0.6 0.9], 'String', ...
        sprintf('%s: attentional modulation along lines through the field (late 200-500 ms, N + F, %s SNR)', PT.(pool), SEL), ...
        'EdgeColor', 'none', 'FontSize', 9.5, 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(FIG, sprintf('transects_%s_%s.png', pool, SEL)), 'Resolution', 250);
    exportgraphics(fig, fullfile(FIG, sprintf('transects_%s_%s.pdf', pool, SEL)), 'ContentType', 'vector');
    close(fig);
    save(fullfile(FIG, sprintf('transects_%s_%s.mat', pool, SEL)), 'PROF', 'PRG', 'th', 'ctr', 'DROP', 'NS', 'BG', 'NB', 'DE', 'dc', 'c0', 'NRAY', 'BAND', 'STEP');
end
diary off

%% ===================================================================
function [mu, lo, hi, ns] = site_boot(T, NB)
% N+F = mean of the monkeys; site = monkey x channel mean; bootstrap over sites within monkey
mu = NaN; lo = NaN; hi = NaN; ns = 0;
if isempty(T), return; end
key = string(T.M) + "_" + string(T.ch);
[uk, ~, g] = unique(key); sm = accumarray(g, T.v, [], @mean); mk = extractBefore(uk, "_");
ns = numel(uk); if ns < 3, return; end
v = {sm(mk == "N"), sm(mk == "F")}; v = v(~cellfun(@isempty, v));
mu = mean(cellfun(@mean, v));
bs = zeros(NB, 1);
for i = 1:NB, bs(i) = mean(cellfun(@(x) mean(x(randi(numel(x), numel(x), 1))), v)); end
lo = prctile(bs, 2.5); hi = prctile(bs, 97.5);
end

function show_map(ax, ex, Mp, al, cl, OBJC, cT)
cm = load([char([92 92]) 'vs03' filesep 'vs03-vandc-2' filesep 'Object_attention' filesep 'Shapes' filesep '_code' filesep 'cmap_3d.mat']);
cmap = cm.cmap_3d;
g = mean(double(ex.img), 3) / 255; g = 0.55 + 0.45 * g; rgb = repmat(g, 1, 1, 3);
C = ind2rgb(round(rescale(Mp, 1, size(cmap, 1), 'InputMin', -cl, 'InputMax', cl)), cmap);
al = 0.92 * al; rgb = (1 - al) .* rgb + al .* C;
image(ax, rgb); hold(ax, 'on');
for c = 1:2
    p = ex.poly{c};
    plot(ax, real(p([1:end 1])) - ex.x0, ex.y0 - imag(p([1:end 1])), '-', 'Color', OBJC(c, :), 'LineWidth', 0.5 + 0.8 * (c == cT));
end
axis(ax, 'image'); set(ax, 'XTick', [], 'YTick', [], 'Box', 'on', 'XColor', [.7 .7 .7], 'YColor', [.7 .7 .7]);
end
