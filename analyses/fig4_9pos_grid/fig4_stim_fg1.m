%% fig4_stim_fg1.m
% Monkey-attended twin of the Fig. 4a example stimuli: same configuration
% (array, rotation, RF at position 3) as fig4_stim_schematic.m, but fg = 1
% (the monkey is the traced object and is drawn on top). Same crop window,
% so the RF positions in fig4_stim_9pos_points_<tag>.csv apply unchanged.
% Check: the fg = 2 crop computed here must equal the saved example image.
% Output: results/fig4/stim/fig4_stim_9pos_<tag>_fg1.png

OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4';
B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];
HX = 1024 / 2; HY = 768 / 2;
outS = fullfile(OUT_DIR, 'stim');
SETS = struct('M', {'N', 'F'}, 'tag', {'N', 'F_trueRF'}, 'arr', {3, []}, 'trueFrame', {false, true});

for k = 1:numel(SETS)
    M = SETS(k).M;
    STIM = [B '_stims' filesep 'monkey' M filesep];
    lg = dir([B 'monkey' M filesep '_logs' filesep 'RANDTAB_ObjAtt_Shapes_nat_9pos4_monkey' M '_*_B1.mat']);
    R = load(fullfile(lg(1).folder, lg(1).name));
    [~, iu] = unique(R.RANDTAB(:, 1));
    A = R.RANDTAB(iu, :);                 % [stim array cones fg class angle cc pos]
    arr = SETS(k).arr; if isempty(arr), arr = unique(A(:, 2))'; end
    pick = [];
    for a = arr
        rows = A(:, 2) == a & A(:, 4) == 2;
        angs = unique(A(rows, 6));
        nP = arrayfun(@(g) numel(unique(A(rows & A(:, 6) == g, 8))), angs);
        if isempty(pick) && any(nP == 9), pick = [a, angs(find(nP == 9, 1))]; end
    end
    a = pick(1); g = pick(2); q = 3;
    S2 = sortrows(A(A(:, 2) == a & A(:, 4) == 2 & A(:, 6) == g, :), 8);
    S1 = sortrows(A(A(:, 2) == a & A(:, 4) == 1 & A(:, 6) == g, :), 8);
    assert(isequal(S1(:, 8), S2(:, 8)), 'fg 1 and fg 2 positions differ');
    s = cell2mat(arrayfun(@(z) R.ALLCOORDS.(sprintf('stim_%d', z)).s, S2(:, 1), 'UniformOutput', false));
    s1 = R.ALLCOORDS.(sprintf('stim_%d', S1(q, 1))).s;
    assert(norm(s1 - s(q, :)) < 1e-6, 'fg 1 stimulus has a different cue position');

    if M == 'N'
        F = load([STIM 'RFs' filesep sprintf('array%d_good_rfs_selection_2024.mat', a)]);
        rf = [nanmedian(F.centrex(F.fin_goods)), nanmedian(F.centrey(F.fin_goods))];
        rfR = median(mean([F.szx(F.fin_goods); F.szy(F.fin_goods)])) / 2;
    else
        ratio_ = 38.05 / 44.82;
        F = load([STIM 'RFs' filesep sprintf('array%d_good_rfs.mat', a)]);
        rf = ratio_ * [nanmedian(F.centrex), nanmedian(F.centrey)];
        if SETS(k).trueFrame, rf(2) = -rf(2); end
        rfR = ratio_ * median(mean([F.szx; F.szy])) / 2;
    end
    I2 = imread([STIM '9pos_nat' filesep sprintf('%03d.bmp', S2(q, 1))]);
    I1 = imread([STIM '9pos_nat' filesep sprintf('%03d.bmp', S1(q, 1))]);
    P = rf + s(q, :) - s;
    Pi = [P(:, 1) + HX, HY - P(:, 2)];
    bg = all(abs(double(I2) - 127.5) < 3, 3);
    [yy, xx] = find(~bg);
    lims = [min([xx; Pi(:, 1)]) max([xx; Pi(:, 1)]) min([yy; Pi(:, 2)]) max([yy; Pi(:, 2)])];
    lims = round(lims + [-1 1 -1 1] * (rfR + 10));
    lims = max(lims, [1 1 1 1]); lims([2 4]) = min(lims([2 4]), [size(I2, 2) size(I2, 1)]);
    C2 = I2(lims(3):lims(4), lims(1):lims(2), :);
    C1 = I1(lims(3):lims(4), lims(1):lims(2), :);
    saved = imread(fullfile(outS, sprintf('fig4_stim_9pos_%s.png', SETS(k).tag)));
    fprintf('monkey %s: stims fg2 %d / fg1 %d; fg2 crop matches saved example: %d; pixels differing fg1 vs fg2: %.1f%%\n', ...
        M, S2(q, 1), S1(q, 1), isequal(C2, saved), 100 * mean(any(C1 ~= C2, 3), 'all'));
    imwrite(C1, fullfile(outS, sprintf('fig4_stim_9pos_%s_fg1.png', SETS(k).tag)));
end
