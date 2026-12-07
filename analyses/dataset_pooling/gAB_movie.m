%% gAB_movie.m
% Within-object attentional modulation over time, pooled over pool A and
% pool B (V1), monkeys N and F: a frame strip and a movie in the style of
% the lines movies (analyses_figaro/movie_v2: one frame per 10 ms, 10 fps).
%   Observations: gA_<M>.mat and gB_<M>.mat (gA_attention.m): one V1 site
%   (SNR >= 2) x one layout whose true RF centre lies on one animal and whose
%   RF does not reach the other animal; value = response with that animal as
%   the target minus with the other animal as the target, same image, same
%   site, in 10-ms bins (TC). Location = RF centre in that animal's template.
%   Each frame: mean over WIN_MS around the frame time, Gaussian kernel
%   average (s.d. KERNEL template units), faded where few observations land.
% Output: results/dataset_pooling/gAB/gAB_frames_<M>.png, gAB_movie_<M>.mp4
%
% Inputs (workspace, optional): MONKEYS, WIN_MS, KERNEL, MIN_W, CLIM,
%   AREA ('V1' default | 'V4': gA_V4_<M>.mat / gB_V4_<M>.mat), GROUPS ('AB')

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('WIN_MS', 'var'), WIN_MS = 30; end
if ~exist('KERNEL', 'var'), KERNEL = 15; end
if ~exist('MIN_W', 'var'), MIN_W = 8; end
if ~exist('CLIM', 'var'), CLIM = 0.12; end
if ~exist('AREA', 'var'), AREA = 'V1'; end
if ~exist('GROUPS', 'var'), GROUPS = 'AB'; end
if strcmp(AREA, 'V1'), ATAG = ''; else, ATAG = ['_' AREA]; end
OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
FIG = fullfile(OUT, 'gAB'); if ~isfolder(FIG), mkdir(FIG); end
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
cm = load([B '_code' filesep 'cmap_3d.mat']); CMAP = cm.cmap_3d;
OBJ = {'Crocodile', 'Monkey'}; PIX = 2;
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');

for M = MONKEYS
    %% pooled observations
    W = []; CL = []; TC = []; CH = [];
    for g = GROUPS
        L = load(fullfile(OUT, ['g' g], sprintf('g%s%s_%s.mat', g, ATAG, M)), 'O', 'TC', 'tbin');
        W = [W; L.O.w]; CL = [CL; L.O.cls]; TC = [TC; L.TC]; CH = [CH; L.O.ch]; %#ok<AGROW>
        tbin = double(L.tbin);
    end
    C = load(fullfile(OUT, sprintf('cov_%s_comp_nat.mat', M)), 'info'); TPL = C.info.TPL;
    nB = numel(tbin);
    hw = round(WIN_MS / 10 / 2);
    TCs = movmean(TC, 2 * hw + 1, 2);                          % WIN_MS sliding average
    fprintf('monkey %s %s: %d observations (%d crocodile, %d monkey), %d sites\n', M, AREA, numel(CL), sum(CL == 1), ...
        sum(CL == 2), numel(unique(CH)));

    %% per animal: raster, kernel weights, smoothed map per time bin
    G = struct();
    for c = 1:2
        w = TPL(c).w;
        bx = [min(real(w)) max(real(w))]; by = [min(imag(w)) max(imag(w))];
        xv = (bx(1) - 0.04 * diff(bx)):PIX:(bx(2) + 0.04 * diff(bx));
        yv = (by(1) - 0.08 * diff(by)):PIX:(by(2) + 0.08 * diff(by));
        [XX, YY] = meshgrid(xv, yv);
        mask = inpolygon(XX, YY, real(w), imag(w));
        s = CL == c;
        ci = round((real(W(s)) - xv(1)) / PIX) + 1; ri = round((imag(W(s)) - yv(1)) / PIX) + 1;
        ok = ci >= 1 & ci <= numel(xv) & ri >= 1 & ri <= numel(yv);
        lin = sub2ind(size(XX), ri(ok), ci(ok));
        h = ceil(3 * KERNEL / PIX); kk = exp(-0.5 * ((-h:h) * PIX / KERNEL) .^ 2);
        bl = @(Z) conv2(conv2(Z, kk, 'same'), kk', 'same');
        Wt = bl(reshape(accumarray(lin, 1, [numel(XX) 1]), size(XX)));
        V = TCs(s, :); V = V(ok, :);
        Mp = zeros([size(XX) nB], 'single');
        for b = 1:nB
            Mp(:, :, b) = bl(reshape(accumarray(lin, V(:, b), [numel(XX) 1]), size(XX))) ./ max(Wt, eps);
        end
        G(c).xv = xv; G(c).yv = yv; G(c).mask = mask; G(c).alpha = min(1, Wt / MIN_W) .* mask; G(c).Mp = Mp;
        G(c).w = w; G(c).cue = TPL(c).cue;
    end
    % pooled time course (site means, on either animal)
    [~, ~, si] = unique(CH);
    S = zeros(max(si), nB); for b = 1:nB, S(:, b) = accumarray(si, TC(:, b), [], @mean); end
    tcm = mean(S, 1); tcse = std(S, 0, 1) / sqrt(size(S, 1));

    %% frame strip: 50-ms windows, 0-500 ms
    WS = 0:50:450;
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 18 6.6], 'Visible', 'off');
    tl = tiledlayout(fig, 4, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
    for c = 1:2
        for q = 1:numel(WS)
            ax = nexttile(tl, (c - 1) * 10 + q);
            inb = tbin >= WS(q) & tbin < WS(q) + 50;
            draw_frame(ax, G(c), mean(G(c).Mp(:, :, inb), 3), CMAP, CLIM);
            title(ax, sprintf('%s, %d-%d ms', OBJ{c}, WS(q), WS(q) + 50), 'FontWeight', 'normal', 'FontSize', 7, 'Visible', 'on');
        end
    end
    cb = colorbar(ax); cb.Layout.Tile = 'east'; colormap(cb, CMAP); clim(ax, [-CLIM CLIM]);
    cb.Label.String = 'target - not target'; cb.FontSize = 7;
    exportgraphics(fig, fullfile(FIG, sprintf('gAB_frames%s_%s.png', ATAG, M)), 'Resolution', 220); close(fig);

    %% movie: one frame per 10-ms bin
    vw = VideoWriter(fullfile(FIG, sprintf('gAB_movie%s_%s.mp4', ATAG, M)), 'MPEG-4'); vw.FrameRate = 10; vw.Quality = 95;
    open(vw);
    fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [50 50 1280 640], 'Visible', 'off');
    for b = 1:nB
        clf(fig);
        for c = 1:2
            ax = axes(fig, 'Units', 'pixels', 'Position', [20 + (c - 1) * 610, 230, 590, 330]);
            draw_frame(ax, G(c), G(c).Mp(:, :, b), CMAP, CLIM);
            text(ax, 0.5, 1.04, sprintf('%s as the target', OBJ{c}), 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
                'FontSize', 14, 'Visible', 'on');
        end
        ax = axes(fig, 'Units', 'pixels', 'Position', [1230 260 16 280]); hold(ax, 'on');
        imagesc(ax, [0 1], linspace(-CLIM, CLIM, 256), linspace(-CLIM, CLIM, 256)'); colormap(ax, CMAP); clim(ax, [-CLIM CLIM]);
        set(ax, 'YDir', 'normal', 'XTick', [], 'YAxisLocation', 'right', 'YLim', [-CLIM CLIM], 'FontSize', 10, ...
            'YTick', [-0.1 0 0.1], 'TickDir', 'out');
        ax = axes(fig, 'Units', 'pixels', 'Position', [120 55 1040 130]); hold(ax, 'on');
        fill(ax, [tbin fliplr(tbin)], [tcm + tcse fliplr(tcm - tcse)], [0.2 0.6 0.35], 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        plot(ax, tbin, tcm, 'Color', [0.1 0.5 0.25], 'LineWidth', 2);
        yline(ax, 0, 'Color', [.6 .6 .6]); xline(ax, 0, ':');
        xline(ax, tbin(b), 'k', 'LineWidth', 2);
        set(ax, 'XLim', [-100 500], 'FontSize', 11, 'TickDir', 'out', 'Box', 'off');
        xlabel(ax, 'Time (ms)'); ylabel(ax, 'Target - not');
        annotation(fig, 'textbox', [0.01 0.92 0.6 0.07], 'String', sprintf('Monkey %s, %s, pools %s:  %d to %d ms', M, AREA, strjoin(cellstr(GROUPS')', ' + '), ...
            round(tbin(b) - WIN_MS / 2), round(tbin(b) + WIN_MS / 2)), 'EdgeColor', 'none', 'FontSize', 16, 'FontWeight', 'bold');
        frame = print(fig, '-RGBImage', '-r100');
        writeVideo(vw, imresize(frame, [640 1280]));
    end
    close(vw); close(fig);
    save(fullfile(FIG, sprintf('gAB%s_%s.mat', ATAG, M)), 'tbin', 'tcm', 'tcse', 'WIN_MS', 'KERNEL');
    fprintf('  saved frames and movie (%d frames)\n', nB);
end

function draw_frame(ax, G, M, cmap, clim_)
hold(ax, 'on');
rgb = ind2rgb(round(rescale(M, 1, size(cmap, 1), 'InputMin', -clim_, 'InputMax', clim_)), cmap);
fill(ax, real(G.w), imag(G.w), [0.92 0.92 0.92], 'EdgeColor', 'none');
image(ax, G.xv, G.yv, rgb, 'AlphaData', G.alpha);
plot(ax, real(G.w([1:end 1])), imag(G.w([1:end 1])), 'Color', [.2 .2 .2], 'LineWidth', 0.8);
set(ax, 'YDir', 'normal', 'DataAspectRatio', [1 1 1], 'XLim', G.xv([1 end]), 'YLim', G.yv([1 end]), 'Visible', 'off');
colormap(ax, cmap); clim(ax, [-clim_ clim_]);
end
