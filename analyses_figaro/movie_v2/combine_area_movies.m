function combine_area_movies(inFiles, labels, outFile)
% combine_area_movies  Put per-area movies side by side in one MP4 (added 2026-12-02).
%   inFiles : cellstr of .mp4 paths (e.g. V1, V4, IT), same frame rate
%   labels  : cellstr of area names written under each panel ('' for none)
%   outFile : output .mp4
% Frames are read in step; shorter movies hold their last frame. Panels are
% padded to a common height with the movie background grey.

n = numel(inFiles);
V = cell(1, n); F = cell(1, n); nf = zeros(1, n);
for i = 1:n
    V{i} = VideoReader(inFiles{i});
    F{i} = read(V{i});                 % H x W x 3 x T
    nf(i) = size(F{i}, 4);
end
H = max(cellfun(@(x) size(x, 1), F));
bg = double(F{1}(end, end, :, 1));     % corner pixel = background grey
T = max(nf);
% label strips (drawn once; no Computer Vision Toolbox needed)
strip = cell(1, n);
for i = 1:n
    W = size(F{i}, 2);
    if isempty(labels{i}), strip{i} = zeros(0, W, 3, 'uint8'); continue; end
    f = figure('Visible', 'off', 'Units', 'pixels', 'Position', [100 100 W 34], 'Color', bg / 255, 'InvertHardcopy', 'off');
    axes('Position', [0 0 1 1], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
    text(0.5, 0.5, labels{i}, 'Color', 'w', 'FontSize', 15, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontName', 'Arial');
    im = print(f, '-RGBImage', '-r96');
    close(f);
    strip{i} = imresize(im, [34 W]);
end
w = VideoWriter(outFile, 'MPEG-4');
w.FrameRate = V{1}.FrameRate;
w.Quality = 95;
open(w);
for t = 1:T
    parts = cell(1, n);
    for i = 1:n
        fr = F{i}(:, :, :, min(t, nf(i)));
        if size(fr, 1) < H
            pad = repmat(uint8(reshape(bg, 1, 1, 3)), H - size(fr, 1), size(fr, 2));
            fr = [fr; pad]; %#ok<AGROW>
        end
        parts{i} = [fr; strip{i}];
    end
    writeVideo(w, cat(2, parts{:}));
end
close(w);
fprintf('Wrote %s (%d frames)\n', outFile, T);
end
