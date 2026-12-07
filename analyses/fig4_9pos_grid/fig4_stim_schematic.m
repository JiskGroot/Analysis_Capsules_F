%% fig4_stim_schematic.m
% Example stimuli for the Illustrator version of Fig. 4.
%   a: one nat_9pos4 stimulus per monkey with the 9 RF positions marked. In
%      the stimulus for position q the objects are shifted so that the
%      array's RF lands on position q; the cue s is logged per stimulus
%      (ALLCOORDS), so position p lies at RF + s(q) - s(p) in image q.
%      Image coordinates: x + HX, HY - y (screen centre origin, y up).
%      RF centre as in make_randatab_shapes_nat_9pos.m: monkey N uses the
%      2024 RF selection (fin_goods), monkey F all RFs of the array scaled by
%      38.05 / 44.82 (pixels per degree F / N).
%   c,d: one comp_back100 image (monkey N).
% Writes to OUT_DIR\stim: fig4_stim_9pos_<M>.png (crop),
% fig4_stim_9pos_points_<M>.csv (positions in crop pixels, RF radius, cue),
% fig4_stim_9pos_check_<M>.png (overlay next to Paolo's annotated stimulus),
% fig4_stim_comp.png.
%
% Inputs (workspace, optional): MONKEYS (default 'NF'), ARRAYS (struct with
% fields N, F; default: the array with a configuration at all 9 positions),
% OUT_DIR

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('TRUE_FRAME', 'var'), TRUE_FRAME = true; end   % false = F RF y as stored = the designed positions (old)
if ~exist('ARRAYS', 'var'),  ARRAYS = struct('N', 3, 'F', []); end
if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];
HX = 1024 / 2; HY = 768 / 2;
outS = fullfile(OUT_DIR, 'stim');
if ~exist(outS, 'dir'), mkdir(outS); end

for M = MONKEYS
    STIM = [B '_stims' filesep 'monkey' M filesep];
    lg = dir([B 'monkey' M filesep '_logs' filesep 'RANDTAB_ObjAtt_Shapes_nat_9pos4_monkey' M '_*_B1.mat']);
    R = load(fullfile(lg(1).folder, lg(1).name));
    [~, iu] = unique(R.RANDTAB(:, 1));
    A = R.RANDTAB(iu, :);                 % [stim array cones fg class angle cc pos]

    % configurations (array, rotation) shown at all 9 positions, attended object on top (fg 2)
    arr = ARRAYS.(M);
    if isempty(arr), arr = unique(A(:, 2))'; end
    pick = [];
    for a = arr
        rows = A(:, 2) == a & A(:, 4) == 2;
        angs = unique(A(rows, 6));
        nP = arrayfun(@(g) numel(unique(A(rows & A(:, 6) == g, 8))), angs);
        fprintf('monkey %s array %d: %d configurations, positions per configuration %s\n', M, a, numel(angs), mat2str(nP'));
        if isempty(pick) && any(nP == 9), pick = [a, angs(find(nP == 9, 1))]; end
    end
    if isempty(pick), error('monkey %s: no configuration with all 9 positions', M); end
    a = pick(1); g = pick(2);
    S = sortrows(A(A(:, 2) == a & A(:, 4) == 2 & A(:, 6) == g, :), 8);
    s = cell2mat(arrayfun(@(z) R.ALLCOORDS.(sprintf('stim_%d', z)).s, S(:, 1), 'UniformOutput', false));

    if M == 'N'
        F = load([STIM 'RFs' filesep sprintf('array%d_good_rfs_selection_2024.mat', a)]);
        rf = [nanmedian(F.centrex(F.fin_goods)), nanmedian(F.centrey(F.fin_goods))];
        rfR = median(mean([F.szx(F.fin_goods); F.szy(F.fin_goods)])) / 2;
    else
        ratio_ = 38.05 / 44.82;
        F = load([STIM 'RFs' filesep sprintf('array%d_good_rfs.mat', a)]);
        rf = ratio_ * [nanmedian(F.centrex), nanmedian(F.centrey)];
        if TRUE_FRAME, rf(2) = -rf(2); end   % F RF files store y down (dataset_pooling/rf_frame_check.m)
        rfR = ratio_ * median(mean([F.szx; F.szy])) / 2;
    end

    q = 3;                                % RF in the centre of the attended object
    I = imread([STIM '9pos_nat' filesep sprintf('%03d.bmp', S(q, 1))]);
    P = rf + s(q, :) - s;                 % 9 x 2, screen coordinates
    Pi = [P(:, 1) + HX, HY - P(:, 2)];    % image pixels
    cue = [s(q, 1) + HX, HY - s(q, 2)];

    % crop to the objects (non-grey pixels) plus the positions
    bg = all(abs(double(I) - 127.5) < 3, 3);
    [yy, xx] = find(~bg);
    lims = [min([xx; Pi(:, 1)]) max([xx; Pi(:, 1)]) min([yy; Pi(:, 2)]) max([yy; Pi(:, 2)])];
    lims = round(lims + [-1 1 -1 1] * (rfR + 10));
    lims = max(lims, [1 1 1 1]); lims([2 4]) = min(lims([2 4]), [size(I, 2) size(I, 1)]);
    C = I(lims(3):lims(4), lims(1):lims(2), :);
    Pc = Pi - [lims(1) lims(3)] + 1;
    cueC = cue - [lims(1) lims(3)] + 1;
    imwrite(C, fullfile(outS, sprintf('fig4_stim_9pos_%s.png', M)));
    T = table((1:9)', Pc(:, 1), Pc(:, 2), repmat(rfR, 9, 1), repmat(size(C, 2), 9, 1), repmat(size(C, 1), 9, 1), ...
        repmat(cueC(1), 9, 1), repmat(cueC(2), 9, 1), ...
        'VariableNames', {'pos', 'x', 'y', 'rf_radius', 'img_w', 'img_h', 'cue_x', 'cue_y'});
    writetable(T, fullfile(outS, sprintf('fig4_stim_9pos_points_%s.csv', M)));
    fprintf('monkey %s: array %d, rotation %.1f deg, stims %s, crop %dx%d px, arc radius %s px\n', M, a, g, ...
        mat2str(S(:, 1)'), size(C, 2), size(C, 1), mat2str(round(vecnorm(Pi - cue, 2, 2))'));

    % check: overlay on the full image, next to the annotated stimulus PNG for position q
    fig = figure('Color', 'w', 'Position', [50 50 1400 520]);
    subplot(1, 2, 1); imshow(I); hold on
    th = linspace(0, 2 * pi, 60);
    for p = 1:9
        plot(Pi(p, 1) + rfR * cos(th), Pi(p, 2) + rfR * sin(th), 'y');
        text(Pi(p, 1), Pi(p, 2), num2str(p), 'Color', 'y', 'HorizontalAlignment', 'center');
    end
    plot(cue(1), cue(2), 'r+', 'MarkerSize', 10);
    title(sprintf('monkey %s: computed positions (image for position 3)', M));
    ex = dir([STIM 'exp' filesep '9pos_nat' filesep sprintf('array_%d_*pos%d_fg2stim_%d.png', a, q, S(q, 1))]);
    if ~isempty(ex)
        subplot(1, 2, 2); imshow(imread(fullfile(ex(1).folder, ex(1).name))); title(ex(1).name, 'Interpreter', 'none');
    end
    exportgraphics(fig, fullfile(outS, sprintf('fig4_stim_9pos_check_%s.png', M)), 'Resolution', 100);
    close(fig);
end

% complex-image example (c, d)
Ic = imread([B '_stims' filesep 'monkeyN' filesep 'comp_back100' filesep '001.bmp']);
imwrite(Ic, fullfile(outS, 'fig4_stim_comp.png'));
