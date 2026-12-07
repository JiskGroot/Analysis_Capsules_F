function en_ma_compare(monkey, MMs, maList, centres, outPng)
%EN_MA_COMPARE Stills of the contribution movies for several sliding-window
% lengths. MMs{i}.(area) is the en_movie_render_N output for maList(i).
% Rows: area x window length; columns: frames whose window centre is
% closest to each entry of centres (ms).

PP = en_paths(monkey);
areas = PP.areas;
nA = numel(areas);
nM = numel(maList);
nC = numel(centres);
rowPx = 190; topPx = 70;
H = topPx + nA * nM * rowPx + 50;
fig = figure('Color', 'w', 'Position', [40 40 1500 H], 'Visible', 'off');
cellW = 0.90 / nC;
r = 0;
for a = 1:nA
    for i = 1:nM
        r = r + 1;
        M = MMs{i}.(areas{a});
        tw = M.OUT.meta.timeWindows;
        tc = mean(tw, 2);
        for c = 1:nC
            [~, f] = min(abs(tc - centres(c)));
            h = plot_post_affine_knn_frame(M.ExampleStimulus, M.ALLCOORDS, M.RTAB384, ...
                M.OUT.bins(f), 'K', M.K, 'alphaFullAt', M.threshold, ...
                'colorRedAt', M.redAt, 'cMaxFixed', M.cMax, 'markerSize', 8, ...
                'alpha', 0.30, 'bgColor', [0.5 0.5 0.5], 'cLow', [0.5 0.5 0.5], ...
                'cHigh', [0.85 0.05 0.05], 'hotScale', true, 'colorHotMaxFactor', 8, ...
                'hardAlphaCutoff', true, 'timeWindow', [], ...
                'showStimulus', tw(f, 1) >= 0, 'enforceK', false);
            set(h.fig, 'Position', [50 50 512 384]);
            fr = getframe(h.fig);
            close(h.fig);
            ax = axes(fig, 'Position', [0.08 + (c - 1) * cellW, (H - topPx - r * rowPx) / H, ...
                cellW * 0.97, (rowPx - 8) / H]);
            image(ax, fr.cdata);
            axis(ax, 'image', 'off');
            text(ax, 0.02, 0.96, sprintf('%d-%d', tw(f, 1), tw(f, 2)), 'Units', 'normalized', ...
                'Color', 'w', 'FontSize', 7, 'VerticalAlignment', 'top');
            if r == 1
                title(ax, sprintf('centre %d ms', centres(c)), 'FontSize', 10);
            end
            if c == 1
                text(ax, -0.05, 0.5, sprintf('%s\n%d-ms window\n(%d bins)', areas{a}, ...
                    maList(i) * 10, maList(i)), 'Units', 'normalized', ...
                    'HorizontalAlignment', 'right', 'FontSize', 9, 'FontWeight', 'bold');
            end
        end
    end
end
annotation(fig, 'textbox', [0.03 (H - 45) / H 0.94 40 / H], 'EdgeColor', 'none', ...
    'FontSize', 11, 'FontWeight', 'bold', 'String', sprintf(['%s lines: decoder contribution ' ...
    '(weight x T - D per site x quartet) for different sliding-window lengths. Each row has its own ' ...
    'pre-stimulus threshold and late colour scale.'], PP.name));
print(fig, outPng, '-dpng', '-r110');
close(fig);
fprintf('Saved %s\n', outPng);
end
