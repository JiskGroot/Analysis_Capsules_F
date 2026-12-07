%% fig4_projection_plot.m
% Frames of the projection onto the example stimulus (fig4_projection.m),
% per monkey: coverage (where the projected RFs land; with the monkey
% anchor also every crocodile placement, faint purple), attention (attend
% monkey - attend crocodile) and activity in time windows, and the
% attention time course on the monkey, on the crocodile and on the
% background (per-site means, mean +- s.e.m. across sites).
%
% Inputs (workspace, optional): ANCHOR, MONKEYS, WINS (time windows, ms),
%   MIN_PTS (kernel-weighted point count below which the map fades), OUT_DIR
% Output: fig4_projection_<ANCHOR>_<M>.{png,pdf}

if ~exist('ANCHOR', 'var'),  ANCHOR = 'monkey'; end
if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('WINS', 'var'),    WINS = [-100 0; 0 100; 100 200; 200 300; 300 400; 400 500]; end
if ~exist('MIN_PTS', 'var'), MIN_PTS = 6; end
if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];
cm = load([B '_code' filesep 'cmap_3d.mat']);
COL_ATT = [46 184 84] / 255;
COL_DIS = [140 71 184] / 255;
FS = 6;
CLIM_ATT = 0.12;
actMap = interp1([0 0.5 1], [1 1 1; 0.95 0.6 0.25; 0.45 0.1 0.05], linspace(0, 1, 256));   % white -> orange -> brown

for M = MONKEYS
    R = load(fullfile(OUT_DIR, sprintf('fig4_projection_%s_%s.mat', ANCHOR, M)));
    % canvas in image pixels (col = x + HX, row = HY - y), cropped around the example animals
    toImg = @(p) [real(p) + R.HX, R.HY - imag(p)];
    obj = [toImg(R.exMonk); toImg(R.exCroc)];
    pad = 90;
    xl = [max(1, floor(min(obj(:, 1)) - pad)), min(1024, ceil(max(obj(:, 1)) + pad))];
    yl = [max(1, floor(min(obj(:, 2)) - pad)), min(768, ceil(max(obj(:, 2)) + pad))];
    nx = diff(xl) + 1; ny = diff(yl) + 1;
    xy = toImg(R.X);
    ix = round(xy(:, 1)) - xl(1) + 1; iy = round(xy(:, 2)) - yl(1) + 1;
    inC = ix >= 1 & ix <= nx & iy >= 1 & iy <= ny & R.Reg ~= 3;
    lin = sub2ind([ny nx], iy(inC), ix(inC));
    sd = R.KERNEL_PX; h = ceil(3 * sd); k = exp(-0.5 * ((-h:h) / sd) .^ 2);
    blur = @(A) conv2(conv2(A, k, 'same'), k', 'same');
    cnt = blur(reshape(accumarray(lin, 1, [ny * nx 1]), ny, nx));
    alphaMap = min(1, cnt / MIN_PTS);
    fieldOf = @(v) blur(reshape(accumarray(lin, v(inC), [ny * nx 1]), ny, nx)) ./ max(cnt, eps);
    bg = 0.6 + 0.4 * repmat(mean(double(R.exImg(yl(1):yl(2), xl(1):xl(2), :)), 3) / 255, 1, 1, 3);
    mOut = toImg([R.exMonk; R.exMonk(1)]); cOut = toImg([R.exCroc; R.exCroc(1)]);

    nW = size(WINS, 1);
    W = 18.3; panW = (W - 1.2) / (nW + 1); panH = panW * ny / nx;
    H = 1.2 + 2 * (panH + 0.55) + 4.2;
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 1 W H], ...
        'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', FS, ...
        'DefaultTextFontSize', FS, 'DefaultAxesLineWidth', 0.5, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
    yTop = H - 0.75 - panH;
    mkimg = @(x0, y0) axes(fig, 'Units', 'centimeters', 'Position', [x0 y0 panW - 0.08 panH]);

    % coverage + crocodile placements
    ax = mkimg(0.3, yTop); hold(ax, 'on');
    image(ax, xl, yl, bg);
    if strcmp(ANCHOR, 'monkey')
        for c = 1:numel(R.crocs)
            p = toImg(R.crocs{c});
            patch(ax, p(:, 1), p(:, 2), COL_DIS, 'FaceAlpha', 0.03, 'EdgeColor', 'none');
        end
    end
    imagesc(ax, xl, yl, cnt, 'AlphaData', 0.6 * min(1, cnt / max(cnt(:)) * 3));
    colormap(ax, flipud(gray));
    plot(ax, mOut(:, 1), mOut(:, 2), 'Color', COL_ATT * 0.8, 'LineWidth', 0.6);
    plot(ax, cOut(:, 1), cOut(:, 2), '--', 'Color', COL_DIS * 0.8, 'LineWidth', 0.6);
    set(ax, 'YDir', 'reverse', 'XLim', xl, 'YLim', yl, 'DataAspectRatio', [1 1 1], 'Visible', 'off');
    text(ax, 0, 1.04, 'RF coverage', 'Units', 'normalized', 'VerticalAlignment', 'bottom', 'Visible', 'on');
    if strcmp(ANCHOR, 'monkey')
        text(ax, 0, -0.04, 'purple: crocodile placements', 'Units', 'normalized', 'VerticalAlignment', 'top', ...
            'Color', COL_DIS * 0.8, 'FontSize', 5);
    end

    % attention and activity frames
    for w = 1:nW
        inB = R.tbin >= WINS(w, 1) & R.tbin < WINS(w, 2);
        for row = 1:2
            if row == 1, v = mean(R.Att(:, inB), 2); else, v = mean(R.Act(:, inB), 2); end
            F = fieldOf(v);
            ax = mkimg(0.3 + panW * w, yTop - (row - 1) * (panH + 0.55)); hold(ax, 'on');
            image(ax, xl, yl, bg);
            imagesc(ax, xl, yl, F, 'AlphaData', 0.9 * alphaMap);
            if row == 1
                colormap(ax, cm.cmap_3d); clim(ax, [-CLIM_ATT CLIM_ATT]);
            else
                colormap(ax, actMap); clim(ax, [0 0.8]);
            end
            plot(ax, mOut(:, 1), mOut(:, 2), 'Color', COL_ATT * 0.8, 'LineWidth', 0.6);
            plot(ax, cOut(:, 1), cOut(:, 2), '--', 'Color', COL_DIS * 0.8, 'LineWidth', 0.6);
            set(ax, 'YDir', 'reverse', 'XLim', xl, 'YLim', yl, 'DataAspectRatio', [1 1 1], 'Visible', 'off');
            if row == 1
                text(ax, 0.5, 1.04, sprintf('%d to %d ms', WINS(w, :)), 'Units', 'normalized', ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Visible', 'on');
            end
            if w == nW
                cb = colorbar(ax, 'eastoutside'); cb.Units = 'centimeters';
                cb.Position = [W - 0.75, ax.Position(2) + 0.1, 0.12, panH - 0.2];
                cb.FontSize = 5; cb.TickDirection = 'out';
                if row == 1
                    cb.Ticks = [-0.1 0 0.1]; cb.Label.String = 'Attend monkey - crocodile';
                else
                    cb.Ticks = [0 0.4 0.8]; cb.Label.String = 'Normalized MUA';
                end
                cb.Label.FontSize = 5;
            end
        end
    end
    annotation(fig, 'textbox', [0.3, yTop + panH / 2 - 0.2, 0.3, 0.4] ./ [W H W H], 'String', '', 'EdgeColor', 'none');

    % attention time course by region
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.3 0.8 6 2.8]); hold(ax, 'on');
    regs = {'monkey', 'crocodile', 'background'}; cols = {COL_ATT, COL_DIS, [.5 .5 .5]};
    for r = 1:3
        A = R.tc.(regs{r});
        mu = mean(A, 1); se = std(A, 0, 1) / sqrt(size(A, 1));
        fill(ax, [R.tbin fliplr(R.tbin)], [mu + se fliplr(mu - se)], cols{r}, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        hL(r) = plot(ax, R.tbin, mu, 'Color', cols{r}, 'LineWidth', 1); %#ok<SAGROW>
        lbl{r} = sprintf('RF on %s (%d sites)', regs{r}, size(A, 1)); %#ok<SAGROW>
    end
    yline(ax, 0, 'Color', [.7 .7 .7]); xline(ax, 0, ':');
    set(ax, 'XLim', [-100 500]);
    xlabel(ax, 'Time (ms)'); ylabel(ax, 'Attend monkey - crocodile');
    legend(ax, hL, lbl, 'Box', 'off', 'Location', 'northwest', 'FontSize', 5);
    title(ax, sprintf('Monkey %s, %s anchor: %d sites', M, ANCHOR, numel(R.use)), 'FontWeight', 'normal');
    set(fig, 'Renderer', 'painters');
    tag = sprintf('fig4_projection_%s_%s', ANCHOR, M);
    exportgraphics(fig, fullfile(OUT_DIR, [tag '.png']), 'Resolution', 250);
    fprintf('saved %s.png\n', tag);
end
