function frames = tri_movie(E, M, outFile, titleStr, grabMs)
% TRI_MOVIE  Movie of exported clean-movie data E drawn as a real-unit area average
% (2026-12-15): M = tri_mesh(E, g, ...) (triangles / hexagons, flat tiles) or
% M = field_prep(E, g, ...) (smooth Gaussian-weighted local mean). Same frames, labels, colour rules and key as
% write_style_movie / style_frame style B:
%   activity (E.Vs): signed diverging colour of the triangle's mean signed value, no fading
%   attention:      hot colour of the mean value, shown where the mean gate passes thr
% Triangles are drawn flat at 0.92 opacity with a faint seam so they read as tiles.
% outFile '' = no movie; grabMs = bin centres (ms) whose frames are returned.
if nargin < 5, grabMs = []; end
H = E.H; W = E.W; frames = {};
bgc = reshape(squeeze(E.img(5, 5, :)), 1, 1, 3);
sgn = isfield(E, 'Vs');
if ~isempty(outFile), vw = VideoWriter(outFile, 'MPEG-4'); vw.FrameRate = 10; if isfield(M, 'fps') && ~isempty(M.fps), vw.FrameRate = M.fps; end, vw.Quality = 95; open(vw); end
fig = figure('Visible', 'off', 'Units', 'pixels', 'Position', [50 50 W H], 'Color', 'k');
ax = axes(fig, 'Units', 'normalized', 'Position', [0 0 1 1]);
isField = isfield(M, 'kind') && strcmp(M.kind, 'field');
% stimulus see-through (2026-12-17): M.stimAlpha scales the activity opacity on the stimulus
% pixels (from E.img), M.outline = [width_px opacity] draws a thin white stimulus outline on top
stimPix = []; edgePix = [];
if (isfield(M, 'stimAlpha') && ~isempty(M.stimAlpha)) || (isfield(M, 'outline') && ~isempty(M.outline))
    sm = max(abs(E.img - bgc), [], 3) > 0.04; stimPix = find(sm);
    if isfield(M, 'outline') && ~isempty(M.outline), edgePix = find(sm & ~imerode(sm, strel('disk', M.outline(1)))); end
end
if ~isField, idv = M.id(:); in = idv > 0; seam = M.gap(:); end
for t = E.frames
    if E.tw(t, 1) >= 0, fr = E.img; else, fr = repmat(bgc, H, W); end
    % per-pixel mean value (and gate), and coverage (0 = nothing drawn)
    if sgn, src = double(E.Vs(:, t)); src(~isfinite(src)) = 0; else, src = double(E.V(:, t)); end
    % optional: activity relative to this frame's background level (median of the background
    % units), so V4/IT show figure-ground contrast the way V1 does (M.relBg = background unit ids)
    if sgn && isfield(M, 'relBg') && ~isempty(M.relBg), src = src - median(src(M.relBg)); end
    vP = zeros(H * W, 1); gP = vP; cP = vP;
    if isField
        for c = 1:numel(M.cls)
            K = M.cls{c};
            vP(K.q) = field_value(K, src, M, H, W, E.top); cP(K.q) = K.cov;   % plain mean unless M.adapt / M.bilat
            if ~sgn
                if isfield(K, 'denW') || isfield(K, 'Pm')   % half kernel with wide-kernel fill, or array squares (2026-12-18): same rule as the value
                    gsrc = double(E.G(:, t)); gsrc(~isfinite(gsrc)) = 0; gP(K.q) = field_value(K, gsrc, M, H, W, E.top);
                else
                    num = gblur(reshape(accumarray(K.pix, double(E.G(K.u, t)), [H * W 1]), H, W), M.sigma);
                    gP(K.q) = num(K.q) ./ K.den;
                end
            end
        end
    else
        tv = M.A * src; vP(in) = tv(idv(in)); cP(in) = 1; cP(seam) = 0.45;
        if ~sgn, tg = M.A * double(E.G(:, t)); gP(in) = tg(idv(in)); end
    end
    % optional (2026-12-18, array squares): normalized Gaussian blur of the pixel map at M.postBlur px
    % (weights = coverage), so square edges and nested squares blend; drawn only where covered before
    if isField && isfield(M, 'postBlur') && ~isempty(M.postBlur) && M.postBlur > 0
        on0 = cP > 0; w = reshape(cP, H, W); bw = max(gblur(w, M.postBlur), 1e-9);
        vP = reshape(gblur(reshape(vP, H, W) .* w, M.postBlur) ./ bw, [], 1);
        gP = reshape(gblur(reshape(gP, H, W) .* w, M.postBlur) ./ bw, [], 1);
        cP = min(1, reshape(bw, [], 1)); vP(~on0) = 0; gP(~on0) = 0; cP(~on0) = 0;
    end
    on = cP > 0;
    if sgn
        top = E.top; bot = E.bot; gam = 1;
        if isfield(M, 'top') && ~isempty(M.top), top = M.top; end
        if isfield(M, 'bot') && ~isempty(M.bot), bot = M.bot; end
        if isfield(M, 'gamma') && ~isempty(M.gamma), gam = M.gamma; end
        C = divColour(vP(on), top, bot, gam); a = 0.92 * ones(nnz(on), 1);
        % optional (2026-12-17, user: remove the spots where there is no activity, keep the
        % stimulus visible through the activity): M.alphaMax = peak opacity; M.fade = [lo hi]
        % in units of the colour scale: transparent below lo, full alphaMax from hi (smoothstep)
        if isfield(M, 'alphaMax') && ~isempty(M.alphaMax), a(:) = M.alphaMax; end
        if isfield(M, 'fade') && ~isempty(M.fade)
            v = vP(on); sn = zeros(size(v)); sn(v > 0) = v(v > 0) / top; sn(v < 0) = -v(v < 0) / abs(bot);
            z = clamp((sn - M.fade(1)) / (M.fade(2) - M.fade(1))); a = a .* z .* z .* (3 - 2 * z);
        end
    else
        thr = E.thr; top = E.top; v = vP(on);
        C = hot(clamp((v - thr) / (top - thr)));
        a = 0.92 * clamp((gP(on) - thr) / (0.3 * (top - thr))) .* min(1, max(0, v / thr));
    end
    A = zeros(H * W, 1); A(on) = a .* cP(on);
    if isfield(M, 'stimAlpha') && ~isempty(M.stimAlpha) && E.tw(t, 1) >= 0, A(stimPix) = A(stimPix) * M.stimAlpha; end
    Cp = zeros(H * W, 3); Cp(on, :) = C;
    % attention, 2026-12-18 (user: a small inactive array inside a large active one leaves a hole):
    % M.fillHoles = max area (px) of an enclosed gap in the shown attention that is drawn instead of
    % left transparent; only pixels with data (covered), at their own value on the colour scale
    % (below threshold = darkest red), opacity M.fillAlpha. Gaps open to the background stay empty.
    if ~sgn && isfield(M, 'fillHoles') && ~isempty(M.fillHoles) && M.fillHoles > 0
        mk = reshape(A > 0.05, H, W); hl = imfill(mk, 'holes') & ~mk;
        hl = hl & ~bwareaopen(hl, M.fillHoles + 1); hl = hl(:) & on;
        if any(hl)
            fa = 0.5; if isfield(M, 'fillAlpha') && ~isempty(M.fillAlpha), fa = M.fillAlpha; end
            Cp(hl, :) = hot(clamp((vP(hl) - E.thr) / (E.top - E.thr))); A(hl) = max(A(hl), fa * cP(hl));
        end
    end
    fr = reshape(fr, [], 3); fr = fr .* (1 - A) + Cp .* A;
    if ~isempty(edgePix) && E.tw(t, 1) >= 0, fr(edgePix, :) = fr(edgePix, :) * (1 - M.outline(2)) + M.outline(2); end
    % array territories (array_prep, 2026-12-18): faint dark border between territories
    if isfield(M, 'seamPix') && ~isempty(M.seamPix), sp = M.seamPix; fr(sp, :) = fr(sp, :) .* (1 - 0.35 * cP(sp)); end
    fr = reshape(fr, H, W, 3);
    cla(ax); image(ax, min(1, max(0, fr))); axis(ax, 'off'); axis(ax, 'image');
    if isfield(M, 'labels')
        for k = 1:numel(M.labels), text(ax, M.labels(k).x, M.labels(k).y, M.labels(k).str, 'Color', [1 1 1 0.8], 'FontSize', 11, 'HorizontalAlignment', 'center'); end
    end
    text(ax, 14, 14, sprintf('%d ms', round(E.tC(t))), 'Color', 'w', 'FontSize', 16, 'FontWeight', 'bold', 'VerticalAlignment', 'top');
    text(ax, W - 14, 14, titleStr, 'Color', 'w', 'FontSize', 14, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
    if sgn
        [ck, tk] = divStops(); bw = 220; bh = 12; x0 = W - 24 - bw; y0 = H - 40;
        sv = linspace(-1, 1, bw);
        bar = [interp1(tk, ck(:, 1), sv); interp1(tk, ck(:, 2), sv); interp1(tk, ck(:, 3), sv)]';
        hold(ax, 'on');
        image(ax, [x0 + 0.5, x0 + bw - 0.5], [y0 + 0.5, y0 + bh - 0.5], repmat(reshape(bar, 1, bw, 3), bh, 1, 1));
        rectangle(ax, 'Position', [x0, y0, bw, bh], 'EdgeColor', 'w', 'LineWidth', 0.75);
        lab = {'suppression', 'enhancement'}; xl = [x0, x0 + bw]; ha = {'left', 'right'};
        for k = 1:2
            text(ax, xl(k), y0 + bh + 4, lab{k}, 'Color', 'w', 'FontSize', 11, 'HorizontalAlignment', ha{k}, 'VerticalAlignment', 'top');
        end
        hold(ax, 'off');
    end
    if ~sgn && isfield(M, 'attKey') && ~isempty(M.attKey)
        % attention colour key (2026-12-23): M.attKey = {title, left label, right label}
        bw = 220; bh = 12; x0 = W - 24 - bw; y0 = H - 40; hold(ax, 'on');
        image(ax, [x0 + 0.5, x0 + bw - 0.5], [y0 + 0.5, y0 + bh - 0.5], repmat(reshape(hot(linspace(0, 1, bw)'), 1, bw, 3), bh, 1, 1));
        rectangle(ax, 'Position', [x0, y0, bw, bh], 'EdgeColor', 'w', 'LineWidth', 0.75);
        text(ax, x0 + bw / 2, y0 - 5, M.attKey{1}, 'Color', 'w', 'FontSize', 11, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        text(ax, x0, y0 + bh + 4, M.attKey{2}, 'Color', 'w', 'FontSize', 11, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
        text(ax, x0 + bw, y0 + bh + 4, M.attKey{3}, 'Color', 'w', 'FontSize', 11, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
        hold(ax, 'off');
    end
    xlim(ax, [0.5 W + 0.5]); ylim(ax, [0.5 H + 0.5]);
    drawnow; f = getframe(ax); img = imresize(f.cdata, [H W]);
    if ~isempty(outFile), writeVideo(vw, img); end
    if any(abs(E.tC(t) - grabMs) < 1), frames{end + 1} = img; end %#ok<AGROW>
end
if ~isempty(outFile), close(vw); end
close(fig);
fprintf('area movie %s: %d real units\n', titleStr, numel(M.keep));
end

function y = clamp(x), y = min(1, max(0, x)); end

function C = divColour(u, top, bot, gam)
% gam > 1 keeps low enhancement paler and spreads the strong end (positive side only)
s = zeros(size(u)); s(u > 0) = u(u > 0) / top; s(u < 0) = u(u < 0) / abs(bot);
s = max(-1, min(1, s)); s(s > 0) = s(s > 0) .^ gam; [ck, tk] = divStops();
C = [interp1(tk, ck(:, 1), s), interp1(tk, ck(:, 2), s), interp1(tk, ck(:, 3), s)];
end

function C = hot(z)
ck = [0.55 0.00 0.00; 0.90 0.10 0.05; 1.00 0.55 0.05; 1.00 0.95 0.30]; tk = [0 0.35 0.7 1];
C = [interp1(tk, ck(:, 1), z), interp1(tk, ck(:, 2), z), interp1(tk, ck(:, 3), z)];
end

function B = gblur(A, s)
B = imgaussfilt(A, s, 'FilterSize', 2 * ceil(3 * s) + 1);   % as field_prep
end
