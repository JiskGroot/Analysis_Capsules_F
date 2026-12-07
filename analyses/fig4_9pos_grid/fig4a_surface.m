%% fig4a_surface.m
% Fig. 4a: attention modulation (attended - distractor) in V1 as the RF steps
% along 9 positions from the attended object, across the gap, onto the
% distractor (dataset nat_9pos4), drawn as a time x position surface.
%
% Rebuild of Paolo's growth_cones_MUA_9pos.m + growth_cones_9points_3d_surface.m
% with two fixes:
%   1. Position 1 is plotted from its own data. The original surface script
%      overwrote it with position 9 (modulation(1,:) = modulation(9,:)).
%   2. The channel set is explicit. Arrays were only tested at a subset of
%      positions (N: only arrays 1 and 3 at position 1), so pooling "all
%      arrays" mixes different channels at different positions; the old
%      "N = 37" was the count at position 1 only. CHAN_SET = 'all' (default)
%      reproduces the original pooling and reports N per position (N: 37-246);
%      'balanced' keeps only the arrays tested at every position (N: arrays
%      1+3, 37 chans; F: arrays 5+7, 19 chans), which in N is too noisy to
%      show the pattern carried by arrays 2/4/5 (see fig4a_qc.m).
% Smoothing along time is done per position; the original smoothed the
% flattened time x position matrix, which bled across positions.
%
% Inputs (workspace, optional): MONKEY, CHAN_SET, POOL, SNR_TH, OUT_DIR
% Needs: fig4_build_cache.m output

if ~exist('MONKEY', 'var'),   MONKEY = 'N'; end
if ~exist('CHAN_SET', 'var'), CHAN_SET = 'all'; end        % 'all' | 'balanced'
if ~exist('POOL', 'var'),     POOL = 'array'; end          % 'array' (as original) | 'channel'
if ~exist('SNR_TH', 'var'),   SNR_TH = 2; end              % min-over-days SNR, as original
if ~exist('OUT_DIR', 'var'),  OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
CODE_DIR = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\';
SMOOTH_MS = 25;        % moving average on pooled traces (original: smooth(x,25))
SURF_SMOOTH_MS = 40;   % rlowess along time for display (original: 40)
CLIM = 0.15;
ZLIM = 0.3;
T_PLOT = [-100 500];

C = load(fullfile(OUT_DIR, sprintf('fig4_cache_%s_9pos.mat', MONKEY)));
tb = double(C.tb(:))';
nPos = numel(C.positions);
nA = numel(C.arrays);
good = C.SNR_day >= SNR_TH;

% arrays with trials in both conditions at each position
tested = all(C.nTrials > 0, 3);                       % nA x nPos
nGoodPerArray = arrayfun(@(a) sum(good & C.chanArray == a), C.arrays);
switch CHAN_SET
    case 'balanced', useArray = all(tested, 2)' & nGoodPerArray > 0;
    case 'all',      useArray = nGoodPerArray > 0;
end

% pooled traces per position and condition
sig = nan(nPos, 2, numel(tb));
nChan = zeros(1, nPos);
arraysAt = cell(1, nPos);
nTr = zeros(nPos, 2);
for p = 1:nPos
    aIdx = find(useArray & tested(:, p)');
    arraysAt{p} = C.arrays(aIdx);
    nTr(p, :) = squeeze(sum(C.nTrials(aIdx, p, :), 1))';
    rows = good & ismember(C.chanArray, C.arrays(aIdx));
    nChan(p) = sum(rows);
    for fg = 1:2
        X = double(squeeze(C.chanMean(rows, p, fg, :)));
        if strcmp(POOL, 'array')
            perArray = cell2mat(arrayfun(@(a) mean(X(C.chanArray(rows) == a, :), 1, 'omitnan'), ...
                C.arrays(aIdx)', 'UniformOutput', false));
            tr = mean(perArray, 1, 'omitnan');
        else
            tr = mean(X, 1, 'omitnan');
        end
        sig(p, fg, :) = movmean(tr, SMOOTH_MS);
    end
end

% channel / trial table
fprintf('\nFig. 4a  monkey %s  CHAN_SET=%s  POOL=%s  SNR>=%g\n', MONKEY, CHAN_SET, POOL, SNR_TH);
fprintf('  pos | arrays            | chans | trials att/dist\n');
for p = 1:nPos
    fprintf('  %3d | %-17s | %5d | %4d / %4d\n', C.positions(p), mat2str(arraysAt{p}), nChan(p), nTr(p, 2), nTr(p, 1));
end

% modulation: baseline-corrected attended - distractor
base = tb < 0;
sigB = sig - mean(sig(:, :, base), 3);
modu = squeeze(sigB(:, 2, :) - sigB(:, 1, :));            % nPos x nT
modS = smoothdata(modu, 2, 'rlowess', SURF_SMOOTH_MS);     % along time only
yFine = 1:0.1:nPos;
Z = interp1(1:nPos, modS, yFine, 'pchip');                 % across positions
tKeep = tb >= T_PLOT(1) & tb <= T_PLOT(2);
[TT, YY] = ndgrid(tb(tKeep), yFine);
Zp = Z(:, tKeep)';

% --- surface ---
cm = load([CODE_DIR 'cmap_3d.mat']);
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 13]);
h = surf(TT, YY, Zp);
h.EdgeColor = 'none';
shading interp
colormap(cm.cmap_3d);
clim([-CLIM CLIM]);
hold on
for p = 1:nPos
    plot3(tb(tKeep), p * ones(1, sum(tKeep)), modS(p, tKeep), 'k', 'LineWidth', 0.75);
end
[~, i0] = min(abs(tb(tKeep)));
plot3(zeros(size(yFine)), yFine, Z(:, find(tKeep, 1) + i0 - 1)', '--', 'Color', [.5 .5 .5], 'LineWidth', 0.75);
axis([T_PLOT 0.5 nPos + 0.5 -ZLIM ZLIM]);
view([-61 42]);
set(gca, 'YDir', 'reverse', 'XTick', -100:100:500, 'YTick', 1:nPos, 'ZTick', [-CLIM 0 CLIM], ...
    'FontName', 'Arial', 'FontSize', 7, 'TickDir', 'out', 'Box', 'off', 'Color', 'none');
grid off
xlabel('Time (ms)', 'FontSize', 8);
ylabel('Position', 'FontSize', 8);
zlabel('Modulation', 'FontSize', 8);
if all(nChan == nChan(1)), nStr = sprintf('N = %d', nChan(1));
else, nStr = sprintf('N = %d-%d', min(nChan), max(nChan)); end
title(sprintf('monkey %s, %s', MONKEY, nStr), 'FontSize', 8, 'FontWeight', 'normal');
set(fig, 'Renderer', 'painters');

tag = sprintf('fig4a_surface_%s_%s_%s', MONKEY, CHAN_SET, POOL);
exportgraphics(fig, fullfile(OUT_DIR, [tag '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(OUT_DIR, [tag '.png']), 'Resolution', 300);

% --- check against Paolo's saved output (same pooling as the original) ---
old_file = sprintf('\\\\vs03\\vs03-vandc-2\\Object_attention\\Shapes\\monkey%s\\ObjAtt_%s_growth_cones.mat', ...
    MONKEY, C.task);
if strcmp(CHAN_SET, 'all') && strcmp(POOL, 'array') && isfile(old_file)
    O = load(old_file);
    n = min(size(O.v1_signal, 3), numel(tb));
    r = arrayfun(@(p) corr(squeeze(O.v1_signal(p, 2, 1:n) - O.v1_signal(p, 1, 1:n)), ...
        squeeze(sig(p, 2, 1:n) - sig(p, 1, 1:n))), 1:nPos);
    d = max(abs(O.v1_signal(:, :, 1:n) - sig(:, :, 1:n)), [], 'all');
    fprintf('  vs Paolo''s saved v1_signal: r(att-dist) per pos = %s, max |diff| = %.3g\n', mat2str(r, 3), d);
end

save(fullfile(OUT_DIR, [tag '.mat']), 'sig', 'modu', 'modS', 'nChan', 'arraysAt', 'nTr', 'tb', ...
    'MONKEY', 'CHAN_SET', 'POOL', 'SNR_TH');
fprintf('  saved %s.{pdf,png,mat}\n', fullfile(OUT_DIR, tag));
