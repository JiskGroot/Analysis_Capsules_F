%% fig4a_pooled_fig.m
% 9-position V1 attention surface, normMUA as is (no extra normalisation,
% no baseline correction), for monkey N, monkey F and both pooled.
% Sites: lines-style SNR (N > 0.7, F > 0.5), artefact channels dropped,
% F at true RF positions. Pooled = one within site x configuration model
% over all sites of both monkeys (sites weighted equally; bootstrap
% resamples sites within monkey and trials within array cells).
% Needs fig4a_final_{N,F,NF}_snrLines.mat.
% Output: results/fig4/fig4a_pooled.png / .pdf

OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4';
CODE_DIR = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\';
TAG = '_snrLines';
SETS = {'N', 'F', 'NF'};
LAB = {'Monkey N', 'Monkey F', 'Monkeys N + F pooled'};
COL_ATT = [46 184 84] / 255; COL_DIS = [140 71 184] / 255; REF = [.78 .78 .78];
nPos = 9; FS = 7; HW = 0.36; CLIM = 0.12;
names = {'Background', 'Border', 'Centre', 'Border', 'Gap', 'Border', 'Centre', 'Border', 'Background'};
cm = load([CODE_DIR 'cmap_3d.mat']);
FLD = {'aW', 'ci', 'pHolm', 'aT', 'aTs', 'tbin', 'nSite', 'siteArr', 'sitesPerPos', 'WIN', 'CON', 'con', 'conCI'};
for i = 1:3
    L = load(fullfile(OUT_DIR, sprintf('fig4a_final_%s%s.mat', SETS{i}, TAG)));
    for f = FLD, A(i).(f{1}) = L.(f{1}); end %#ok<SAGROW>
    if isfield(L, 'siteMk'), A(i).siteMk = L.siteMk; else, A(i).siteMk = repmat(SETS{i}, 1, L.nSite); end
end
% VIEW: 'crocodile' = crocodile attended - monkey attended, crocodile at 2-4 (as recorded, fg2 - fg1);
%       'monkey'    = monkey attended - crocodile attended, positions renumbered 10 - p so the
%                     attended monkey sits at 2-4 (old 6-8) and the crocodile at 6-8 (old 2-4).
% The object contrast (2-4 vs 6-8) is the same number in both views.
% VIEW may be one view for all rows or a cell with one view per row (N, F, pooled).
% 'preferred' = each monkey's preferred object attended: N monkey, F crocodile, pooled monkey.
if ~exist('VIEW', 'var'), VIEW = 'crocodile'; end
if ischar(VIEW) && strcmp(VIEW, 'preferred'), VIEWS = {'monkey', 'crocodile', 'monkey'}; OUT_NAME = 'fig4a_pooled_preferred';
elseif ischar(VIEW), VIEWS = repmat({VIEW}, 1, 3);
    if strcmp(VIEW, 'monkey'), OUT_NAME = 'fig4a_pooled_monkeyAtt'; else, OUT_NAME = 'fig4a_pooled'; end
else, VIEWS = VIEW; OUT_NAME = 'fig4a_pooled_mixed';
end
rv = 9:-1:1;
for i = 1:3
    if strcmp(VIEWS{i}, 'monkey')
        A(i).aW = -A(i).aW(rv); A(i).ci = -A(i).ci(rv, [2 1]); A(i).pHolm = A(i).pHolm(rv);
        A(i).aT = -A(i).aT(rv, :); A(i).aTs = -A(i).aTs(rv, :); A(i).sitesPerPos = A(i).sitesPerPos(rv);
    end
end
viewNote = [' Rows: ' strjoin(strcat(LAB, {': '}, VIEWS, {' attended'}), '; ') '. Crocodile view = crocodile attended - monkey attended ' ...
    '(crocodile at 2-4, as recorded); monkey view = monkey attended - crocodile attended, positions renumbered 10 - p (monkey at 2-4).'];
SHOW_PREF = ~isempty(regexp(OUT_NAME, 'preferred|mixed', 'once'));   % per-animal effect panel
zl = [min(-0.25, 0.05 * floor(min(arrayfun(@(a) min(a.aTs(:)), A)) / 0.05)), ...
      max(0.2, 0.05 * ceil(max(arrayfun(@(a) max(a.aTs(:)), A)) / 0.05))];
xl = 0.05 * ceil(max(arrayfun(@(a) max(abs(a.ci(:))), A)) / 0.05 + 0.3);
if ~exist('PER_ROW', 'var'), PER_ROW = true; end   % own vertical range, colour scale and profile axis per row
if ~exist('STYLE', 'var'), STYLE = 'surface'; end    % 'surface' (smooth, interpolated across positions) | 'ribbons'
if ~exist('SURF_SMOOTH_MS', 'var'), SURF_SMOOTH_MS = 60; end   % extra Gaussian window for the surface (display only)
ZCAP = {[], [], [-0.2 0.2]};                          % fixed vertical range per row ([] = fit to data)
% example stimulus per row (pooled row: monkey N's), from fig4_stim_schematic.m
STIM = {'N', 'F_trueRF', 'N'};
STIM_LAB = {'monkey N', 'monkey F', 'monkey N'};
STIM_ALIGN = 'F_trueRF';                              % rotate every example so its RF arc matches this one

H = 25.4 + 5.6 * SHOW_PREF;
W = 25;
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 0.5 W H], ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', FS, ...
    'DefaultTextFontSize', FS, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
for i = 1:3
    a = A(i); y0 = H - 1.0 - 7.25 * i;
    if numel(unique(a.siteMk)) > 1
        nTxt = sprintf('n = %d sites (N %d, F %d), %d arrays', a.nSite, sum(a.siteMk == 'N'), sum(a.siteMk == 'F'), ...
            numel(unique(a.siteArr)));
    else
        nTxt = sprintf('n = %d sites, %d arrays', a.nSite, numel(unique(a.siteArr)));
    end

    % example stimulus with the 9 RF positions
    drawStim(fig, [0.3 y0 + 0.5 4.6 4.6], fullfile(OUT_DIR, 'stim'), STIM{i}, STIM_LAB{i}, COL_ATT, COL_DIS, FS, STIM_ALIGN, VIEWS{i});

    ax = axes(fig, 'Units', 'centimeters', 'Position', [6.4 y0 9.2 5.4]); hold(ax, 'on');
    tK = a.tbin >= -100 & a.tbin <= 500; tR = a.tbin(tK);
    if PER_ROW
        zr = a.aTs(:, tK);
        zlR = [0.05 * floor((min(zr(:)) - 0.01) / 0.05), 0.05 * ceil((max(zr(:)) + 0.01) / 0.05)];
        clR = 0.02 * ceil(0.7 * max(abs(a.aTs(:, a.tbin >= 0 & a.tbin <= 500)), [], 'all') / 0.02);
        xlR = 0.05 * ceil(max(abs(a.ci(:))) / 0.05 + 0.2);
    else
        zlR = zl; clR = CLIM; xlR = xl;
    end
    if ~isempty(ZCAP{i}), zlR = ZCAP{i}; end
    if diff(zlR) > 0.35, zStep = 0.1; else, zStep = 0.05; end
    if strcmp(STYLE, 'surface')
        % as Paolo's draft / fig4_nature: extra temporal smoothing, pchip
        % across positions; values beyond the vertical range are clamped
        M = smoothdata(a.aT(:, tK), 2, 'gaussian', SURF_SMOOTH_MS / 5);   % 5-ms bins
        yF = 1:0.1:nPos;
        Z = interp1(1:nPos, M, yF, 'pchip');
        Z = min(max(Z, zlR(1)), zlR(2));
        surf(ax, tR, yF, Z, 'EdgeColor', 'none', 'FaceColor', 'interp');
        % lines as in Paolo's draft: each position over time + all positions at t = 0
        dz = 0.006 * diff(zlR);                                % lift lines just above the surface
        for p = 1:nPos
            r = find(abs(yF - p) < 1e-9, 1);
            plot3(ax, tR, p * ones(size(tR)), Z(r, :) + dz, 'k', 'LineWidth', 0.6);
        end
        [~, t0] = min(abs(tR));
        plot3(ax, tR(t0) * ones(size(yF)), yF, Z(:, t0)' + dz, 'k', 'LineWidth', 0.6);
    else
        for p = 1:nPos
            z = a.aTs(p, tK);
            surf(ax, tR, p + [-HW; HW], [z; z], [z; z], 'EdgeColor', 'none', 'FaceColor', 'interp');
            plot3(ax, tR, (p + HW) * ones(size(tR)), z, 'Color', [.1 .1 .1], 'LineWidth', 0.4);
        end
    end
    colormap(ax, cm.cmap_3d); clim(ax, [-clR clR]);
    axis(ax, [-100 500 0.5 nPos + 0.5 zlR]); view(ax, [-61 42]);
    set(ax, 'YDir', 'reverse', 'XTick', 0:200:400, 'YTick', 1:nPos, ...
        'ZTick', zStep * (ceil(zlR(1) / zStep):floor(zlR(2) / zStep)), 'Color', 'none');
    xlabel(ax, 'Time (ms)'); ylabel(ax, 'RF position'); zlabel(ax, 'Att - dist (normMUA)');
    title(ax, sprintf('%s, %s attended:  %s', LAB{i}, VIEWS{i}, nTxt), 'FontWeight', 'bold', 'HorizontalAlignment', 'left', ...
        'Units', 'normalized', 'Position', [-0.05 1.05]);
    if PER_ROW || i == 1
        cb = colorbar(ax, 'Units', 'centimeters', 'Position', [16.0 y0 + 1.5 0.2 2.4]);
        cb.Label.String = 'Att - dist'; cb.TickDirection = 'out';
    end

    ax = axes(fig, 'Units', 'centimeters', 'Position', [18.0 y0 3.2 5.4]); hold(ax, 'on');
    patch(ax, [-xlR xlR xlR -xlR], [1.5 1.5 4.5 4.5], COL_ATT, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    patch(ax, [-xlR xlR xlR -xlR], [5.5 5.5 8.5 8.5], COL_DIS, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    xline(ax, 0, 'Color', REF);
    plot(ax, a.aW, 1:nPos, '-', 'Color', [.45 .45 .45]);
    for p = 1:nPos
        c = [.5 .5 .5];
        if p >= 2 && p <= 4, c = COL_ATT; elseif p >= 6 && p <= 8, c = COL_DIS; end
        plot(ax, a.ci(p, :), [p p], 'Color', c, 'LineWidth', 1.2);
        plot(ax, a.aW(p), p, 'o', 'MarkerSize', 4, 'MarkerFaceColor', c, 'MarkerEdgeColor', 'w');
        s = stars(a.pHolm(p));
        if ~isempty(s)                                     % stars just above the estimate
            text(ax, a.aW(p), p - 0.3, s, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                'FontSize', FS - 0.5);
        end
    end
    set(ax, 'YDir', 'reverse', 'YLim', [0.5 nPos + 0.5], 'XLim', [-xlR xlR], 'YTick', 1:nPos, ...
        'YTickLabel', compose('%d %s (%d)', (1:nPos)', string(names'), a.sitesPerPos(:)), 'YAxisLocation', 'right');
    xlabel(ax, sprintf('Att - dist %d-%d ms (95%% CI)', a.WIN));
    title(ax, sprintf('att - dist object %+.3f [%+.3f %+.3f]', a.con(1), a.conCI(1, :)), 'FontWeight', 'normal', ...
        'FontSize', FS - 1);
end
if SHOW_PREF
    % attention effect on each animal (attended - unattended, 200-500 ms), per monkey
    COL_ANIM = [0.30 0.42 0.22; 0.55 0.33 0.18];           % crocodile, monkey
    ANIM = {'Crocodile', 'Monkey'};
    axP = axes(fig, 'Units', 'centimeters', 'Position', [6.4 2.4 4.6 3.2]); hold(axP, 'on');
    yline(axP, 0, 'Color', REF);
    hP = gobjects(1, 2);
    for m = 1:2
        cn = A(m).CON(:, 1);
        for o = 1:2
            keys = {'(crocodile)', '(monkey)'};
            j = find(contains(cn, keys{o}));
            x = m + (o - 1.5) * 0.28;
            plot(axP, [x x], A(m).conCI(j, :), '-', 'Color', COL_ANIM(o, :), 'LineWidth', 1.5);
            hP(o) = plot(axP, x, A(m).con(j), 'o', 'MarkerSize', 5, 'MarkerFaceColor', COL_ANIM(o, :), 'MarkerEdgeColor', 'w');
            text(axP, x, A(m).conCI(j, 2) + 0.012, sprintf('%+.2f', A(m).con(j)), 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'bottom', 'FontSize', FS - 1, 'Color', COL_ANIM(o, :));
        end
    end
    set(axP, 'XLim', [0.4 2.6], 'YLim', [-0.05 0.25], 'XTick', 1:2, 'XTickLabel', {'Monkey N', 'Monkey F'});
    ylabel(axP, sprintf('Attended - unattended\n%d-%d ms (95%% CI)', A(1).WIN));
    legend(axP, hP, ANIM, 'Location', 'eastoutside', 'Box', 'off', 'FontSize', FS - 1);
    title(axP, 'Attention effect on each animal', 'FontWeight', 'bold', 'HorizontalAlignment', 'left', ...
        'Units', 'normalized', 'Position', [-0.2 1.06]);
    annotation(fig, 'textbox', [13.0 2.4 11.5 3.2] ./ [W H W H], 'EdgeColor', 'none', 'FontSize', FS, ...
        'VerticalAlignment', 'middle', 'Interpreter', 'none', 'String', { ...
        'The attention effect is carried mainly by one animal in each monkey: the monkey in N, the crocodile in F.', ...
        'Each monkey is therefore shown with its preferred animal as the attended object (at positions 2-4);', ...
        'the pooled data follow N (70% of the sites). Same data as the crocodile-attended version; only the sign', ...
        'and the position numbering differ, and the attended - distractor object contrast is identical.'});
end
annotation(fig, 'textbox', [0.01 0.003 0.98 0.045], 'VerticalAlignment', 'bottom', 'EdgeColor', 'none', 'FontSize', FS - 1, 'Color', [.35 .35 .35], ...
    'String', ['normMUA, no baseline correction; sites: lines-style SNR (N > 0.7, F > 0.5), artefact channels dropped; ' ...
    'F at true RF positions. Within site x configuration model; 95% CI hierarchical bootstrap (sites within monkey + trials); ' ...
    '* Holm P < 0.05 over 9 positions. Surface: 60-ms Gaussian smoothing, pchip across positions; pooled vertical axis fixed at \pm0.2 (values beyond clamped). Vertical axis, colour scale and profile axis are scaled per row.' viewNote]);
set(fig, 'Renderer', 'painters');           % lines on the surface stay visible (as in Paolo's script)
exportgraphics(fig, fullfile(OUT_DIR, [OUT_NAME '.png']), 'Resolution', 300);
exportgraphics(fig, fullfile(OUT_DIR, [OUT_NAME '.pdf']), 'ContentType', 'vector');

function drawStim(fig, pos, stimDir, tag, lab, COL_ATT, COL_DIS, FS, alignTag, view)
% example nat_9pos4 stimulus with the 9 RF positions: true RF size, coloured
% by what lies there in the attended condition (green attended object,
% purple distractor, grey background / gap), joined by the arc around the
% start cue; numbers outside the arc
if strcmp(view, 'monkey')
    img = imread(fullfile(stimDir, sprintf('fig4_stim_9pos_%s_fg1.png', tag)));   % monkey traced, on top
else
    img = imread(fullfile(stimDir, sprintf('fig4_stim_9pos_%s.png', tag)));
end
P = readtable(fullfile(stimDir, sprintf('fig4_stim_9pos_points_%s.csv', tag)));
rotTxt = '';
if ~strcmp(tag, alignTag)
    % rotate image and RF positions about the image centre so that the 9
    % positions sit at the same angles around the cue as in the reference
    R = readtable(fullfile(stimDir, sprintf('fig4_stim_9pos_points_%s.csv', alignTag)));
    va = @(T) atan2(-(T.y - T.cue_y(1)), T.x - T.cue_x(1));            % visual angle (y up)
    th = angle(mean(exp(1i * (va(R) - va(P)))));                      % counter-clockwise, rad
    bg = double(img(5, 5, :));
    % blend with the background through a rotated soft mask: no seam at the old image edge
    mask = imrotate(ones(size(img, 1), size(img, 2)), rad2deg(th), 'bilinear', 'loose');
    mask = min(1, max(0, (mask - 0.02) / 0.96));
    imgR = double(imrotate(img, rad2deg(th), 'bilinear', 'loose'));
    for k = 1:size(imgR, 3)
        imgR(:, :, k) = imgR(:, :, k) + (1 - mask) * bg(k);
    end
    imgR = uint8(min(255, imgR));
    c0 = [(size(img, 2) + 1) / 2, (size(img, 1) + 1) / 2];
    c1 = [(size(imgR, 2) + 1) / 2, (size(imgR, 1) + 1) / 2];
    rot = @(x, y) deal(c1(1) + (x - c0(1)) * cos(th) + (y - c0(2)) * sin(th), ...
                       c1(2) - (x - c0(1)) * sin(th) + (y - c0(2)) * cos(th));
    [P.x, P.y] = rot(P.x, P.y);
    [cxr, cyr] = rot(P.cue_x(1), P.cue_y(1)); P.cue_x(:) = cxr; P.cue_y(:) = cyr;
    img = imgR;
    rotTxt = sprintf(', rotated %.0f%s', abs(rad2deg(th)), char(176));
end
ax = axes(fig, 'Units', 'centimeters', 'Position', pos); hold(ax, 'on');
image(ax, img); axis(ax, 'image'); set(ax, 'YDir', 'reverse', 'Visible', 'off');
cx = P.cue_x(1); cy = P.cue_y(1);
ang = unwrap(atan2(P.y - cy, P.x - cx)); rad = hypot(P.x - cx, P.y - cy);
u = linspace(1, height(P), 200);
aU = interp1(1:height(P), ang, u, 'pchip'); rU = interp1(1:height(P), rad, u, 'pchip');
plot(ax, cx + rU .* cos(aU), cy + rU .* sin(aU), ':', 'Color', [1 1 1] * 0.95, 'LineWidth', 0.8);
th = linspace(0, 2 * pi, 60);
for q = 1:height(P)
    if strcmp(view, 'monkey'), qL = 10 - q; else, qL = q; end   % displayed position number
    c = [.55 .55 .55];
    if qL >= 2 && qL <= 4, c = COL_ATT; elseif qL >= 6 && qL <= 8, c = COL_DIS; end
    r = P.rf_radius(q);
    patch(ax, P.x(q) + r * cos(th), P.y(q) + r * sin(th), c, 'FaceAlpha', 0.85, 'EdgeColor', 'w', 'LineWidth', 0.5);
    d = [P.x(q) - cx, P.y(q) - cy]; d = d / norm(d);
    tp = [P.x(q), P.y(q)] + d * (r + 13);
    if tp(1) < 10 || tp(1) > size(img, 2) - 10 || tp(2) < 10 || tp(2) > size(img, 1) - 10
        tp = [P.x(q), P.y(q)] - d * (r + 13);                % label inside the arc near the image edge
    end
    text(ax, tp(1), tp(2), num2str(qL), 'Color', 'w', 'FontWeight', 'bold', ...
        'FontSize', FS - 0.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end
text(ax, 0.5, -0.02, sprintf('Example, %s%s; %s attended', lab, rotTxt, view), 'Units', 'normalized', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', FS - 1, 'Color', [.3 .3 .3]);
end

function s = stars(p)
if p < 0.001, s = '***'; elseif p < 0.01, s = '**'; elseif p < 0.05, s = '*'; else, s = ''; end
end
