function h = capture_example(~, plotFcn, ~, Tall, AC, AT, ex, R, SNR, varargin)
% CAPTURE_EXAMPLE  Stand-in for make_activity_movie_clean used by export_array_rf.m (2026-12-18):
% true RF positions on the example stimulus (ProjectionMode 'raw_pixels', only the example
% stimulus: Nilson = stimulus + its colour pair, Figaro = its layout group of repeats x colours)
% and the normalised activity (same z as the movies) of every selected site in every time bin.
switch func2str(plotFcn)
    case 'plot_projected_activity_on_example_stim', f = @proj_sites_N;
    case 'plot_projected_activity_lines_v2', f = @proj_sites_F;
    otherwise, error('capture_example: unknown projection %s', func2str(plotFcn));
end
nT = size(R.timeWindows, 1);
for tb = 1:nT
    g = f(Tall, AC, AT, ex, R, SNR, varargin{:}, 'TimeBin', tb, 'StimIdx', ex, 'ProjectionMode', 'raw_pixels');
    close(g.fig);
    if tb == 1, h = struct('X', double(g.X), 'Y', double(g.Y), 'S', g.S, 'V', nan(numel(g.X), nT), 'tw', double(R.timeWindows)); end
    assert(isequal(g.S, h.S), 'capture_example: sites changed between bins');
    h.V(:, tb) = double(g.V);
end
end
