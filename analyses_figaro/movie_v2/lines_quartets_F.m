function Q = lines_quartets_F(cfg)
% LINES_QUARTETS_F  Balanced stimulus groups for the Figaro lines set, built
% from the stimulus geometry instead of fixed stimulus numbers.
%
% The 216 Figaro line stimuli are 18 layouts (3 V1 arrays x RF at 2/4/6 widths
% from the junction x 2 mirror images) x target arm (2) x colour (2) x 3 exact
% repeats (stim k, k+8, k+16 share one bitmap). Each layout group therefore has
% 12 stimuli, with target arm and colour fully crossed (3 each). Pooling the
% repeats gives one T - D per site and layout instead of three noisy copies.
%
% Q(g).stims      12 stimulus numbers of layout g
% Q(g).targetFig  true where the t_fig arm of the first stimulus is the target
% Q(g).colour     ALLMAT col 8 of each stimulus
% Q(g).cone       ALLMAT col 3 (RF distance from the junction in widths)
% Q(g).array      ALLMAT col 2
% Q(g).exStim     first stimulus of the layout (its geometry is used)
% Q(g).pairs      [n x 2] same-target colour-swap pairs (for activity averaging)

S = load(fullfile(cfg.logsDir, 'ObjAtt_lines_monkeyF_20240402_B1'), 'ALLCOORDS');  AC = S.ALLCOORDS;
Sr = load(fullfile(cfg.logsDir, 'RANDTAB_lines_monkeyF_BMP.mat'), 'ALLTAB');  AT = Sr.ALLTAB;
nS = size(AT, 1);
G = zeros(nS, 6);
for k = 1:nS
    c = AC.(sprintf('stim_%d', k));
    G(k, :) = round([double(c.s(:)') double(c.t_fig(:)') double(c.t_back(:)')]);
end
ends = sort([G(:, 3) * 1e4 + G(:, 4), G(:, 5) * 1e4 + G(:, 6)], 2);
[~, ~, lay] = unique([G(:, 1:2) ends], 'rows', 'stable');
Q = struct('stims', {}, 'targetFig', {}, 'colour', {}, 'cone', {}, 'array', {}, 'exStim', {}, 'pairs', {});
for g = 1:max(lay)
    k = find(lay == g)';
    tf = all(G(k, 3:4) == G(k(1), 3:4), 2)';           % t_fig = the same arm end as stim k(1)
    col = AT(k, 8)';
    % target x colour must be crossed and balanced
    cnt = [nnz(tf & col == 1), nnz(tf & col == 2), nnz(~tf & col == 1), nnz(~tf & col == 2)];
    assert(numel(unique(cnt)) == 1 && cnt(1) > 0, 'lines_quartets_F: layout %d is not balanced (%s).', g, mat2str(cnt));
    pr = zeros(0, 2);
    for side = [true false]
        a = k(tf == side & col == 1);  b = k(tf == side & col == 2);
        pr = [pr; a(:) b(:)]; %#ok<AGROW>
    end
    Q(g) = struct('stims', k, 'targetFig', tf, 'colour', col, 'cone', AT(k(1), 3), 'array', AT(k(1), 2), 'exStim', k(1), 'pairs', pr);
end
end
