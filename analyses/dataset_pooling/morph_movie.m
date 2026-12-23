%% morph_movie.m
% Within-object attentional modulation over time for the morph series
% (comp2, comp3, comp4), in the style of gAB_movie.m: one frame per 10 ms.
%   Observations: gC[_V4]_<M>.mat (gA_attention.m GROUP 'C'): one site x one
%   layout, RF centre on one object, RF disc not reaching the other object;
%   value = response with that object as the target minus with the other as
%   the target (same image, same site), 10-ms bins, own -100-0 ms mean
%   subtracted (as morph_spread.m). Location = RF centre in that object's
%   template of that complexity level.
%   Maps are split by START CUE (the shared junction point s): pooling both
%   start ends would mirror the spread. Filled yellow dot = start cue,
%   open dot = other end.
%   Each frame: WIN_MS sliding mean, Gaussian kernel average (s.d. KERNEL
%   template units), faded where few observations land (MIN_W).
% Output: results/dataset_pooling/gC/morph_movie[_V4]_<M>.mp4 and
%   morph_frames[_V4]_<M>.png (50-ms windows)
% Inputs (workspace, optional): MONKEYS ('NF'), AREA ('V1'), WIN_MS (30),
%   KERNEL (15), MIN_W (8), CLIM (struct N, F)

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('AREA', 'var'), AREA = 'V1'; end
if ~exist('WIN_MS', 'var'), WIN_MS = 30; end
if ~exist('KERNEL', 'var'), KERNEL = 15; end
if ~exist('MIN_W', 'var'), MIN_W = 8; end
if ~exist('CLIM', 'var'), CLIM = struct('N', 0.16, 'F', 0.10); end
if strcmp(AREA, 'V1'), ATAG = ''; else, ATAG = ['_' AREA]; end
OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
FIG = fullfile(OUT, 'gC');
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
cm = load([B '_code' filesep 'cmap_3d.mat']); CMAP = cm.cmap_3d;
FBAD_V1 = [20 24 27 30 31 32 35 37 39 40 45 46 47 48 51 52 53 54 55 56 60 61 62 63 64];
SETS = {'comp2', 'comp3', 'comp4'}; LVL = {'Morph 2', 'Morph 3', 'Silhouette (4)'};
OBJ = {'Crocodile', 'Monkey'}; PIX = 2;
LC = [0.62 0.70 0.86; 0.30 0.45 0.75; 0.08 0.16 0.45];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');

for M = MONKEYS
    cl_ = CLIM.(M);
    D = load(fullfile(FIG, sprintf('gC%s_%s.mat', ATAG, M)), 'O', 'TC', 'tbin');
    O = D.O; TC = D.TC; tbin = double(D.tbin(:)'); nB = numel(tbin);
    keep = true(numel(O.m), 1);
    if M == 'F' && strcmp(AREA, 'V1'), keep = ~ismember(O.ch, FBAD_V1); end
    O = structfun(@(v) v(keep, :), O, 'UniformOutput', false); TC = TC(keep, :);
    TC = TC - mean(TC(:, tbin < 0), 2);
    hw = round(WIN_MS / 10 / 2);
    TCs = movmean(TC, 2 * hw + 1, 2);

    %% maps: level x object x start cue
    G = struct();
    for L = 1:3
        C = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, SETS{L})), 'info'); TPL = C.info.TPL;
        for c = 1:2
            w = TPL(c).w;
            bx = [min(real(w)) max(real(w))]; by = [min(imag(w)) max(imag(w))];
            xv = (bx(1) - 0.04 * diff(bx)):PIX:(bx(2) + 0.04 * diff(bx));
            yv = (by(1) - 0.08 * diff(by)):PIX:(by(2) + 0.08 * diff(by));
            [XX, YY] = meshgrid(xv, yv);
            mask = inpolygon(XX, YY, real(w), imag(w));
            h = ceil(3 * KERNEL / PIX); kk = exp(-0.5 * ((-h:h) * PIX / KERNEL) .^ 2);
            bl = @(Z) conv2(conv2(Z, kk, 'same'), kk', 'same');
            for q = 1:2
                s = O.ds == L & O.cls == c & O.cue == q;
                ci = round((real(O.w(s)) - xv(1)) / PIX) + 1; ri = round((imag(O.w(s)) - yv(1)) / PIX) + 1;
                ok = ci >= 1 & ci <= numel(xv) & ri >= 1 & ri <= numel(yv);
                lin = sub2ind(size(XX), ri(ok), ci(ok));
                Wt = bl(reshape(accumarray(lin, 1, [numel(XX) 1]), size(XX)));
                V = TCs(s, :); V = V(ok, :);
                Mp = zeros([size(XX) nB], 'single');
                for b = 1:nB
                    Mp(:, :, b) = bl(reshape(accumarray(lin, V(:, b), [numel(XX) 1]), size(XX))) ./ max(Wt, eps);
                end
                G(L, c, q).xv = xv; G(L, c, q).yv = yv; G(L, c, q).alpha = min(1, Wt / MIN_W) .* mask;
                G(L, c, q).Mp = Mp; G(L, c, q).w = w; G(L, c, q).cue = TPL(c).cue; G(L, c, q).start = q;
                G(L, c, q).n = sum(s); G(L, c, q).nSite = numel(unique(O.ch(s)));
            end
        end
        % level time course: site means over all observations of the level
        r = O.ds == L; [~, ~, si] = unique(O.ch(r)); Tr = TC(r, :);
        S = zeros(max(si), nB); for b = 1:nB, S(:, b) = accumarray(si, Tr(:, b), [], @mean); end
        TCM(L, :) = mean(S, 1); TCSE(L, :) = std(S, 0, 1) / sqrt(size(S, 1)); %#ok<SAGROW>
    end
    fprintf('monkey %s %s, observations per level x object x start cue:\n', M, AREA);
    for L = 1:3, fprintf('  %-15s %s\n', LVL{L}, mat2str(reshape([G(L, :, :).n], 1, []))); end

    %% frame sheet: 50-ms windows 0-500 ms, rows = level x object x start cue
    WS = 50:50:450;
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 34 26], 'Visible', 'off');
    tl = tiledlayout(fig, 12, numel(WS), 'TileSpacing', 'tight', 'Padding', 'compact');
    tl.Units = 'normalized'; tl.OuterPosition = [0.09 0 0.91 0.955];
    for L = 1:3
        for c = 1:2
            for q = 1:2
                for k = 1:numel(WS)
                    ax = nexttile(tl);
                    inb = tbin >= WS(k) & tbin < WS(k) + 50;
                    draw_frame(ax, G(L, c, q), mean(G(L, c, q).Mp(:, :, inb), 3), CMAP, cl_);
                    if k == 1
                        text(ax, -0.08, 0.5, sprintf('%s\n%s, start %d', LVL{L}, OBJ{c}, q), 'Units', 'normalized', ...
                            'HorizontalAlignment', 'right', 'FontSize', 7, 'Visible', 'on', 'Clipping', 'off');
                    end
                    if L == 1 && c == 1 && q == 1
                        title(ax, sprintf('%d-%d ms', WS(k), WS(k) + 50), 'FontWeight', 'normal', 'FontSize', 7, 'Visible', 'on');
                    end
                end
            end
        end
    end
    cb = colorbar(ax); cb.Layout.Tile = 'east'; colormap(cb, CMAP); clim(ax, [-cl_ cl_]);
    cb.Label.String = 'target - not target (normMUA)'; cb.FontSize = 7;
    annotation(fig, 'textbox', [0 0.965 1 0.035], 'String', sprintf('Monkey %s, %s: morph series, target - not target over time (yellow dot = start cue)', M, AREA), ...
        'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontSize', 11, 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(FIG, sprintf('morph_frames%s_%s.png', ATAG, M)), 'Resolution', 200); close(fig);

    %% movie: rows = levels, columns = crocodile start 1 | start 2 | monkey start 1 | start 2
    vw = VideoWriter(fullfile(FIG, sprintf('morph_movie%s_%s.mp4', ATAG, M)), 'MPEG-4'); vw.FrameRate = 10; vw.Quality = 95;
    open(vw);
    FW = 1600; FH = 1000;
    fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [50 50 FW FH], 'Visible', 'off');
    for b = 1:nB
        clf(fig);
        for L = 1:3
            y0 = FH - 140 - L * 235;
            for c = 1:2
                for q = 1:2
                    col = (c - 1) * 2 + q;
                    ax = axes(fig, 'Units', 'pixels', 'Position', [150 + (col - 1) * 345, y0, 330, 220]);
                    draw_frame(ax, G(L, c, q), G(L, c, q).Mp(:, :, b), CMAP, cl_);
                    if L == 1
                        text(ax, 0.5, 1.10, sprintf('%s, start cue %d', OBJ{c}, q), 'Units', 'normalized', ...
                            'HorizontalAlignment', 'center', 'FontSize', 13, 'Visible', 'on');
                    end
                end
            end
            annotation(fig, 'textbox', 'Units', 'pixels', 'Position', [5 y0 + 90 140 40], 'String', LVL{L}, ...
                'EdgeColor', 'none', 'FontSize', 13, 'FontWeight', 'bold', 'Color', LC(L, :));
        end
        ax = axes(fig, 'Units', 'pixels', 'Position', [1545 330 16 420]); hold(ax, 'on');
        imagesc(ax, [0 1], linspace(-cl_, cl_, 256), linspace(-cl_, cl_, 256)'); colormap(ax, CMAP); clim(ax, [-cl_ cl_]);
        set(ax, 'YDir', 'normal', 'XTick', [], 'YAxisLocation', 'right', 'YLim', [-cl_ cl_], 'FontSize', 10, 'TickDir', 'out');
        ax = axes(fig, 'Units', 'pixels', 'Position', [150 70 1340 105]); hold(ax, 'on');
        for L = 1:3
            fill(ax, [tbin fliplr(tbin)], [TCM(L, :) + TCSE(L, :) fliplr(TCM(L, :) - TCSE(L, :))], LC(L, :), 'FaceAlpha', 0.2, 'EdgeColor', 'none');
            plot(ax, tbin, TCM(L, :), 'Color', LC(L, :), 'LineWidth', 2);
        end
        yline(ax, 0, 'Color', [.6 .6 .6]); xline(ax, 0, ':');
        xline(ax, tbin(b), 'k', 'LineWidth', 2);
        set(ax, 'XLim', [-100 500], 'FontSize', 11, 'TickDir', 'out', 'Box', 'off');
        xlabel(ax, 'Time (ms)'); ylabel(ax, 'Target - not');
        annotation(fig, 'textbox', 'Units', 'pixels', 'Position', [10 FH - 60 1200 50], 'String', ...
            sprintf('Monkey %s, %s, morph series:  %d to %d ms', M, AREA, round(tbin(b) - WIN_MS / 2), round(tbin(b) + WIN_MS / 2)), ...
            'EdgeColor', 'none', 'FontSize', 18, 'FontWeight', 'bold');
        frame = print(fig, '-RGBImage', '-r100');
        frame = imresize(frame, [FH FW]);
        writeVideo(vw, frame);
        if abs(tbin(b) - 305) < 5, imwrite(frame, fullfile(FIG, sprintf('morph_movie_still%s_%s.png', ATAG, M))); end
    end
    close(vw); close(fig);
    fprintf('  saved morph_movie%s_%s.mp4 (%d frames) and frame sheet\n', ATAG, M, nB);
end

function draw_frame(ax, G, M, cmap, clim_)
hold(ax, 'on');
rgb = ind2rgb(round(rescale(M, 1, size(cmap, 1), 'InputMin', -clim_, 'InputMax', clim_)), cmap);
fill(ax, real(G.w), imag(G.w), [0.92 0.92 0.92], 'EdgeColor', 'none');
image(ax, G.xv, G.yv, rgb, 'AlphaData', G.alpha);
plot(ax, real(G.w([1:end 1])), imag(G.w([1:end 1])), 'Color', [.2 .2 .2], 'LineWidth', 0.8);
o = 3 - G.start;
plot(ax, real(G.cue(G.start)), imag(G.cue(G.start)), 'o', 'MarkerSize', 7, 'MarkerFaceColor', [0.98 0.80 0.10], 'MarkerEdgeColor', 'k');
plot(ax, real(G.cue(o)), imag(G.cue(o)), 'o', 'MarkerSize', 6, 'MarkerFaceColor', 'none', 'MarkerEdgeColor', [0.3 0.3 0.3]);
set(ax, 'YDir', 'normal', 'DataAspectRatio', [1 1 1], 'XLim', G.xv([1 end]), 'YLim', G.yv([1 end]), 'Visible', 'off');
colormap(ax, cmap); clim(ax, [-clim_ clim_]);
end
