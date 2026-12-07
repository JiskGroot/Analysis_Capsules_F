%% fig4b_stim_examples.m
% Example stimuli of the grid task (back_grid_half_NEW1, full objects) and
% how the 60 RF positions cover the objects.
%   Per stimulus z the logged cue position s(z) (ALLCOORDS) fixes the
%   translation of the (unrotated) object pair. The targeted array's RF
%   centre follows from the generator (make_randatab_shapes_back_grid_half_NEW.m):
%   s(z) = 0.7 * (s_template - grid(rr)) + RF, so RF = s(z) - 0.7*(s_template - grid(rr))
%   (should be the same for every z; printed as a check).
%   In a reference image q, the RF of image z sits at RF + s(q) - s(z).
%   Other V1 arrays: their RF centres (RF files) shifted the same way; the
%   file centres are scaled so that the targeted array matches the derived RF.
% Columns: examples (fg 2 and fg 1 of one position, two more positions), then
% the coverage map on the reference image.
%
% Inputs (workspace, optional): MONKEYS, EX (struct N/F: grid positions to show), OUT_DIR
% Output: fig4b_stim_examples.png / .pdf

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
if ~exist('TRUE_FRAME', 'var'), TRUE_FRAME = true; end   % false = F RFs\ y as stored (old)
if ~exist('EX', 'var'), EX = struct('N', [8 30 52], 'F', [8 30 52]); end
ROOT = '\\vs03\vs03-vandc-2\Object_attention\Shapes\';
HX = 512; HY = 384; SCALE = 0.7;
COL_RF = [1 0.85 0];
COL_OTH = [0.2 0.8 1];

% grid in the template frame (generator)
nrows = 11;
[xc, yc] = meshgrid(1:nrows, 1:nrows);
xc = (xc(:) - nrows / 3.5) .* 70; yc = (yc(:) + nrows / 9) .* 25;
xc(1:2:end) = []; yc(1:2:end) = [];
grid = [xc yc];

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 42 7.2 * numel(MONKEYS)], ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', 7, 'DefaultTextFontSize', 7);
tl = tiledlayout(fig, numel(MONKEYS), 5, 'TileSpacing', 'compact', 'Padding', 'compact');
for M = MONKEYS
    L = load([ROOT 'monkey' M '\_logs\RANDTAB_shapes_back_grid_half_NEW1_monkey' M '.mat'], 'RANDTAB', 'ALLCOORDS');
    TF = load([ROOT 'monkey' M '\_logs\temp_figs.mat']);
    sT = TF.temp_figures.class2_complexity4.cues(1, :);         % template cue of the array object (monkey)
    % one row per stimulus: the logs keep no ALLMAT, and the general RANDTAB
    % is incomplete, so take the union of the session RANDTABs
    fl = dir([ROOT 'monkey' M '\_logs\RANDTAB_ObjAtt_Shapes_back_grid_half_NEW1_monkey' M '_*.mat']);
    RT = L.RANDTAB;
    for i = 1:numel(fl), Ls = load(fullfile(fl(i).folder, fl(i).name), 'RANDTAB'); RT = [RT; Ls.RANDTAB]; end %#ok<AGROW>
    [~, iu] = unique(RT(:, 1));
    A = RT(iu, :);
    A = A(A(:, 9) == 0, :);                                      % full objects
    arr = unique(A(:, 2));
    S = cell2mat(arrayfun(@(z) L.ALLCOORDS.(sprintf('stim_%d', z)).s(:)', A(:, 1), 'UniformOutput', false));
    RFz = S - SCALE * (sT - grid(A(:, 8), :));
    RF = mean(RFz, 1);
    fprintf('monkey %s: array %d, %d full stimuli, %d positions; derived RF centre (%.1f, %.1f) px, spread %.2f px\n', ...
        M, arr, size(A, 1), numel(unique(A(:, 8))), RF, max(vecnorm(RFz - RF, 2, 2)));

    % target RF size and scale from the file the generator used (RFs_GAC)
    F0 = load(sprintf('%s_stims\\monkey%s\\RFs_GAC\\array%d_good_rfs.mat', ROOT, M, arr));
    c0 = [nanmedian(F0.centrex) nanmedian(F0.centrey)];
    k = mean(RF ./ c0);
    fprintf('  RFs_GAC target centre (%.1f, %.1f): scale to stimulus px %.3f (x %.3f, y %.3f)\n', c0, k, RF ./ c0);
    if M == 'F'                                                  % radius as in the generator
        rad = k * median(mean([F0.szx; F0.szy] / 2)) / 2 / 1.65;
    else
        rad = k * median(mean([F0.szx; F0.szy])) / 2 / 1.65;
    end
    % other V1 arrays (older RF maps in RFs\): offsets to the target array in the
    % same map, in stimulus pixels (monkey F maps in monkey N pixels, as in the
    % 9-position generator), added to the derived target RF
    if M == 'F', kO = 38.05 / 44.82; else, kO = 1; end
    cen = nan(8, 2);
    for a = 1:8
        fa = sprintf('%s_stims\\monkey%s\\RFs\\array%d_good_rfs.mat', ROOT, M, a);
        if isfile(fa), Fa = load(fa); cen(a, :) = [nanmedian(Fa.centrex) nanmedian(Fa.centrey)]; end
    end
    % F RFs\ files store y DOWN (dataset_pooling/rf_frame_check.m); RFs_GAC is y up
    if M == 'F' && TRUE_FRAME, cen(:, 2) = -cen(:, 2); end
    oth = RF + kO * (cen - cen(arr, :));
    fprintf('  target in RFs\\ map (scaled) (%.1f, %.1f) vs derived (%.1f, %.1f)\n', kO * cen(arr, :), RF);
    fprintf('  V1 arrays 1-8 RF centres (stimulus px): %s\n', mat2str(round(oth), 4));
    if norm(kO * cen(arr, :) - RF) > 5                           % old map does not match the stimulus RF
        fprintf('  RFs\\ map inconsistent with the stimulus RF: other arrays not drawn\n');
        oth(:) = NaN;
    end

    % examples: fg 2 and fg 1 of the first position, fg 2 of the others
    ex = EX.(M);
    show = [ex(1) 2; ex(1) 1; ex(2) 2; ex(3) 2];
    for j = 1:size(show, 1)
        z = A(A(:, 8) == show(j, 1) & A(:, 4) == show(j, 2), 1);
        I = imread(sprintf('%s_stims\\monkey%s\\back_grid_half_NEW\\%03d.bmp', ROOT, M, z));
        ax = nexttile(tl);
        image(ax, I); axis(ax, 'image', 'off'); hold(ax, 'on');
        plot(ax, HX, HY, '+', 'Color', 'r', 'MarkerSize', 5, 'LineWidth', 1);
        drawRF(ax, RF, rad, COL_RF, HX, HY);
        plot(ax, oth(:, 1) + HX, HY - oth(:, 2), 'o', 'Color', COL_OTH, 'MarkerSize', 3, 'LineWidth', 0.8);
        if show(j, 2) == 2, who = 'monkey in front'; else, who = 'crocodile in front'; end
        title(ax, {sprintf('Monkey %s, grid position %d', M, show(j, 1)), sprintf('%s (stimulus %d)', who, z)}, ...
            'FontWeight', 'normal');
    end

    % coverage on the reference image (first example, fg 2)
    q = find(A(:, 8) == ex(1) & A(:, 4) == 2, 1);
    Iq = imread(sprintf('%s_stims\\monkey%s\\back_grid_half_NEW\\%03d.bmp', ROOT, M, A(q, 1)));
    f2 = A(:, 4) == 2;
    P = RF + S(q, :) - S(f2, :);                                  % target RF of every image, in image q
    ax = nexttile(tl);
    image(ax, Iq); axis(ax, 'image', 'off'); hold(ax, 'on');
    for a = 1:8
        if a == arr || any(isnan(oth(a, :))), continue; end
        Po = oth(a, :) + S(q, :) - S(f2, :);
        plot(ax, Po(:, 1) + HX, HY - Po(:, 2), '.', 'Color', [COL_OTH 0.6], 'MarkerSize', 2);
    end
    plot(ax, P(:, 1) + HX, HY - P(:, 2), 'o', 'MarkerFaceColor', COL_RF, 'MarkerEdgeColor', 'k', ...
        'MarkerSize', 3, 'LineWidth', 0.3);
    drawRF(ax, P(A(f2, 8) == ex(1), :), rad, COL_RF, HX, HY);
    xlim(ax, [min([P(:, 1); 0]) + HX - 40, max(P(:, 1)) + HX + 40]);
    ylim(ax, [HY - max(P(:, 2)) - 40, HY - min(P(:, 2)) + 40]);
    if all(isnan(oth(setdiff(1:8, arr), 1))), sub = 'other arrays: RF map not usable'; else, sub = 'blue: same grid for the other V1 arrays'; end
    title(ax, {sprintf('Monkey %s: all 60 RF positions of array %d (yellow)', M, arr), sub}, 'FontWeight', 'normal');
end
exportgraphics(fig, fullfile(OUT_DIR, 'fig4b_stim_examples.png'), 'Resolution', 250);
exportgraphics(fig, fullfile(OUT_DIR, 'fig4b_stim_examples.pdf'), 'ContentType', 'image', 'Resolution', 250);
fprintf('saved %s\n', fullfile(OUT_DIR, 'fig4b_stim_examples.{png,pdf}'));

function drawRF(ax, c, r, col, HX, HY)
th = linspace(0, 2 * pi, 60);
if isnan(r), r = 15; end
for i = 1:size(c, 1)
    plot(ax, c(i, 1) + HX + r * cos(th), HY - c(i, 2) - r * sin(th), '-', 'Color', col, 'LineWidth', 1);
end
end
