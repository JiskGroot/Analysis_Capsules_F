%% fig4b_grid_map.m
% Fig. 4b: map of V1 attention modulation (attended - distractor) over the
% two objects. The pair of objects was shifted so that one array's RF landed
% on each of 60 grid positions (dataset back_grid_half_NEW1, full objects);
% the 60 per-position values are interpolated with a biharmonic spline
% (griddata 'v4'). No RF profiles are used.
%
% Rebuild of Paolo's growth_cones_MUA_half_back_grid.m with these fixes:
%   1. Position 56 enters with its own value (F: 20 att / 4 dist trials).
%      The original skipped it inside an `if rr ~= 56` (meant for the
%      latency fit) and so fed 0 into the interpolation.
%   2. Geometry without hand offsets: grid positions are 0.7 * all_coords and
%      the outlines (grid_obj_coords.mat) are already in that frame; the
%      original +[141 -21] shifts were just 0.7 * [201 -30].
%   3. Orientation as on the screen (y up). The original imagesc plot was
%      upside down relative to the stimulus (FLIP_LIKE_DRAFT reproduces it).
%   4. The map is only drawn over the sampled grid: MASK = 'box' (default)
%      crops to the grid's bounding box (the four corner positions were
%      removed by the checkerboard, so the corners are extrapolated by at most
%      one grid step); 'hull' crops to the convex hull (no extrapolation).
%   5. Positions without trials in both conditions are left out explicitly
%      (crosses in the plot): F position 40 and N position 56 have no
%      correct distractor trials, which is why the original skipped 40/56.
%
% Inputs (workspace, optional): MONKEY, SNR_TH, WIN, FLIP_LIKE_DRAFT, OUT_DIR
% Needs: fig4_build_cache.m output

if ~exist('MONKEY', 'var'),          MONKEY = 'F'; end
if ~exist('SNR_TH', 'var'),          SNR_TH = 5; end            % min-over-days SNR, as original
if ~exist('WIN', 'var'),             WIN = [200 500]; end       % ms, as original (tb >= 200)
if ~exist('FLIP_LIKE_DRAFT', 'var'), FLIP_LIKE_DRAFT = false; end
if ~exist('MIN_TRIALS', 'var'),      MIN_TRIALS = 1; end        % per condition and position
if ~exist('MASK', 'var'),            MASK = 'box'; end          % 'box' | 'hull'
if ~exist('OUT_DIR', 'var'),         OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
CODE_DIR = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\';
SMOOTH_MS = 40;      % moving average on pooled traces (original: smooth(x,40))
SCALE = 0.7;         % object-frame -> screen-pixel ratio used to make the stimuli
CLIM = 0.1;
COL_ATT = [46 184 84] / 255;
COL_DIS = [140 71 184] / 255;

C = load(fullfile(OUT_DIR, sprintf('fig4_cache_%s_grid.mat', MONKEY)));
tb = double(C.tb(:))';
good = C.SNR_day >= SNR_TH;
nChan = sum(good);
nPos = numel(C.positions);

% per-position pooled traces and modulation
sig = nan(nPos, 2, numel(tb));
sigRaw = sig;
for p = 1:nPos
    for fg = 1:2
        tr = mean(double(squeeze(C.chanMean(good, p, fg, :))), 1, 'omitnan');
        sigRaw(p, fg, :) = tr;
        sig(p, fg, :) = movmean(tr, SMOOTH_MS);                % display traces only
    end
end
att = squeeze(sig(:, 2, :) - sig(:, 1, :));
inWin = tb >= WIN(1) & tb <= WIN(2);
modVal = mean(sigRaw(:, 2, inWin) - sigRaw(:, 1, inWin), 3);    % window mean of the unsmoothed traces
nTr = squeeze(sum(C.nTrials, 1));                 % nPos x 2

% grid positions (make_randatab_shapes_back_grid_half_NEW.m), stimulus frame
nrows = 11;
[xc, yc] = meshgrid(1:nrows, 1:nrows);
xc = (xc(:) - nrows / 3.5) .* 70;
yc = (yc(:) + nrows / 9) .* 25;
xc(1:2:end) = [];
yc(1:2:end) = [];
P = SCALE * [xc yc];
P = P(C.positions, :);

% positions need trials in both conditions (correct trials only; some grid
% positions have none in the distractor condition)
valid = all(nTr >= MIN_TRIALS, 2) & ~isnan(modVal);

fprintf('\nFig. 4b  monkey %s  arrays %s  SNR>=%g  N = %d channels  window %d-%d ms\n', ...
    MONKEY, mat2str(C.arrays), SNR_TH, nChan, WIN);
fprintf('  %d positions, trials per position att %d-%d, dist %d-%d (total %d / %d)\n', nPos, ...
    min(nTr(:, 2)), max(nTr(:, 2)), min(nTr(:, 1)), max(nTr(:, 1)), sum(nTr(:, 2)), sum(nTr(:, 1)));
fprintf('  dropped (< %d trials in a condition): %s\n', MIN_TRIALS, mat2str(C.positions(~valid)));
fprintf('  < 5 trials in a condition: %s\n', mat2str(C.positions(any(nTr < 5, 2) & valid)));
fprintf('  position 56: modulation %.3f (att %d / dist %d trials); map range %.3f to %.3f\n', ...
    modVal(C.positions == 56), nTr(C.positions == 56, 2), nTr(C.positions == 56, 1), ...
    min(modVal(valid)), max(modVal(valid)));

% interpolation over the sampled region only
O = load([CODE_DIR 'grid_obj_coords.mat']);       % X,Y attended (RF) object; X2,Y2 distractor
Pv = P(valid, :);
[xq, yq] = meshgrid(floor(min(P(:, 1))):ceil(max(P(:, 1))), floor(min(P(:, 2))):ceil(max(P(:, 2))));
Zq = griddata(Pv(:, 1), Pv(:, 2), modVal(valid), xq, yq, 'v4');
if strcmp(MASK, 'hull')
    hull = convhull(Pv(:, 1), Pv(:, 2));
    Zq(~inpolygon(xq, yq, Pv(hull, 1), Pv(hull, 2))) = NaN;
end

% --- map ---
cm = load([CODE_DIR 'cmap_3d.mat']);
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 8]);
tl = tiledlayout(fig, 1, 1, 'Padding', 'compact');
ax = nexttile(tl);
imagesc(ax, xq(1, :), yq(:, 1), Zq, 'AlphaData', ~isnan(Zq));
hold(ax, 'on');
colormap(ax, cm.cmap_3d);
clim(ax, [-CLIM CLIM]);
plot(ax, O.X, O.Y, 'Color', COL_ATT * 0.8, 'LineWidth', 1.5);
plot(ax, O.X2, O.Y2, 'Color', COL_DIS * 0.8, 'LineWidth', 1.5);
plot(ax, Pv(:, 1), Pv(:, 2), '.', 'Color', [.3 .3 .3], 'MarkerSize', 4);
plot(ax, P(~valid, 1), P(~valid, 2), 'x', 'Color', [.3 .3 .3], 'MarkerSize', 4);
axis(ax, 'equal', 'tight', 'off');
if FLIP_LIKE_DRAFT, set(ax, 'YDir', 'reverse'); else, set(ax, 'YDir', 'normal'); end
text(ax, max(O.X), max(O.Y), 'Attended', 'Color', COL_ATT * 0.8, 'FontName', 'Arial', 'FontSize', 8, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
text(ax, min(O.X2), min(O.Y2), 'Distractor', 'Color', COL_DIS * 0.8, 'FontName', 'Arial', 'FontSize', 8, ...
    'VerticalAlignment', 'top');
cb = colorbar(ax);
cb.Layout.Tile = 'east';
cb.Ticks = [-CLIM 0 CLIM];
cb.Label.String = 'Modulation';
set(cb, 'FontName', 'Arial', 'FontSize', 7, 'TickDirection', 'out');
title(ax, sprintf('monkey %s, N = %d', MONKEY, nChan), 'FontName', 'Arial', 'FontSize', 8, 'FontWeight', 'normal');
set(fig, 'Renderer', 'painters');

tag = sprintf('fig4b_grid_map_%s', MONKEY);
if FLIP_LIKE_DRAFT, tag = [tag '_flipped']; end
if SNR_TH ~= 5, tag = sprintf('%s_snr%g', tag, SNR_TH); end   % keep the figure's SNR>=5 outputs intact
exportgraphics(fig, fullfile(OUT_DIR, [tag '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(OUT_DIR, [tag '.png']), 'Resolution', 300);

% per-position table
T = table(C.positions(:), P(:, 1), P(:, 2), modVal, nTr(:, 2), nTr(:, 1), ...
    'VariableNames', {'pos', 'x', 'y', 'modulation', 'trials_att', 'trials_dist'});
writetable(T, fullfile(OUT_DIR, [tag '_positions.csv']));
save(fullfile(OUT_DIR, [tag '.mat']), 'sig', 'att', 'modVal', 'P', 'nTr', 'nChan', 'tb', 'MONKEY', 'SNR_TH', 'WIN');
fprintf('  saved %s.{pdf,png,mat,_positions.csv}\n', fullfile(OUT_DIR, tag));
