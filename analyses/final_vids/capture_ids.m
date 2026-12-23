function h = capture_ids(~, plotFcn, ~, Tall, AC, AT, ex, R, SNR, varargin)
% CAPTURE_IDS  Stand-in for make_activity_movie_clean used by export_array_proj.m (2026-12-18):
% projects time bin 1 exactly as the movie does (proj_sites copy of the projection) and returns
% h with h.S (site) and h.G (stimulus group) of every projected point.
switch func2str(plotFcn)
    case 'plot_projected_activity_on_example_stim', f = @proj_sites_N;
    case 'plot_projected_activity_lines_v2', f = @proj_sites_F;
    otherwise, error('capture_ids: unknown projection %s', func2str(plotFcn));
end
h = f(Tall, AC, AT, ex, R, SNR, varargin{:}, 'TimeBin', 1); close(h.fig);
end
