function write_style_movie(E, outFile, S, titleStr)
% WRITE_STYLE_MOVIE  Write the frames of exported clean-movie data E (the 'Export'
% output of render_att_clean / make_activity_movie_clean) in drawing style S
% (see style_frame.m) to an mp4. One 10-ms bin per frame, frames E.frames
% (-50..500 ms), label = bin centre; 1024 x 768, 10 frames/s, as the other movies.
if nargin < 4, titleStr = E.title; end
P = style_prep(E);
vw = VideoWriter(outFile, 'MPEG-4'); vw.FrameRate = 10; vw.Quality = 95; open(vw);
fig = figure('Visible', 'off', 'Units', 'pixels', 'Position', [50 50 E.W E.H], 'Color', 'k');
ax = axes(fig, 'Units', 'normalized', 'Position', [0 0 1 1]);
dark = strcmp(S.base, 'paper');
if dark, c = [0.2 0.2 0.2]; else, c = [1 1 1]; end
for t = E.frames
    fr = style_frame(E, P, t, S);
    cla(ax); image(ax, min(1, max(0, fr))); axis(ax, 'off'); axis(ax, 'image');
    text(ax, 14, 14, sprintf('%d ms', round(E.tC(t))), 'Color', c, 'FontSize', 16, ...
        'FontWeight', 'bold', 'VerticalAlignment', 'top');
    if ~isempty(titleStr)
        text(ax, E.W - 14, 14, titleStr, 'Color', c, 'FontSize', 14, ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
    end
    if isfield(S, 'signed') && S.signed && isfield(E, 'Vs')
        % colour key, bottom right: suppression | enhancement (no middle label, user 2026-12-10)
        [ck, tk] = divStops(); bw = 220; bh = 12; x0 = E.W - 24 - bw; y0 = E.H - 40;
        sv = linspace(-1, 1, bw);
        bar = [interp1(tk, ck(:, 1), sv); interp1(tk, ck(:, 2), sv); interp1(tk, ck(:, 3), sv)]';
        hold(ax, 'on');
        image(ax, [x0 + 0.5, x0 + bw - 0.5], [y0 + 0.5, y0 + bh - 0.5], repmat(reshape(bar, 1, bw, 3), bh, 1, 1));
        rectangle(ax, 'Position', [x0, y0, bw, bh], 'EdgeColor', c, 'LineWidth', 0.75);
        lab = {'suppression', 'enhancement'}; xl = [x0, x0 + bw]; ha = {'left', 'right'};
        for k = 1:2
            text(ax, xl(k), y0 + bh + 4, lab{k}, 'Color', c, 'FontSize', 11, 'HorizontalAlignment', ha{k}, 'VerticalAlignment', 'top');
        end
        hold(ax, 'off');
    end
    xlim(ax, [0.5 E.W + 0.5]); ylim(ax, [0.5 E.H + 0.5]);
    drawnow; f = getframe(ax);
    writeVideo(vw, imresize(f.cdata, [E.H E.W]));
end
close(vw); close(fig);
fprintf('style %s movie: %s | %d frames %d..%d ms | %d dots (%d synthetic) | thr %.3g top %.3g\n', ...
    S.id, outFile, numel(E.frames), E.tw(E.frames(1), 1), E.tw(E.frames(end), 2), ...
    numel(E.xs), nnz(E.isSyn), E.thr, E.top);
end
