% run_publication_figures.m
% Generates publication-quality figures for V1, V4, and IT:
%   1. Normalised activity by thickness tier x along-position
%   2. Attentional propagation latency vs. along-position
%
% Each figure is saved as:
%   - <name>_<AREA>_snr0p70.pdf  (vector, opens directly in Illustrator)
%   - <name>_<AREA>_snr0p70.png  (300 dpi raster, for quick review)
%
% A combined multi-page PDF (all_areas_publication.pdf) is also written to
% cfg.resultsDir — one page per figure, 6 pages total.
%
% Run from any directory; paths are resolved via config_thick().

clear;
cfg       = config_thick();
scriptDir = fileparts(mfilename('fullpath'));

areas = {'V1', 'V4', 'IT'};

% ---- Shared parameters (override per-script defaults) ----
N_GC            = 3;
EXCLUDE_OVERLAP = true;
SNR_THR         = 0.7;

% ---- Combined output PDF (Illustrator file) ----
combinedPDF = fullfile(cfg.resultsDir, 'all_areas_publication.pdf');
if exist(combinedPDF,'file'), delete(combinedPDF); end
firstPage = true;

for ai = 1:numel(areas)
    AREA = areas{ai};
    fprintf('\n========== %s ==========\n', AREA);

    % ---- Activity figure ----
    SMOOTH_W = 3;
    run(fullfile(scriptDir, 'plot_activity_along_norm'));

    if firstPage
        exportgraphics(fig, combinedPDF, 'ContentType','vector', 'BackgroundColor','white');
        firstPage = false;
    else
        exportgraphics(fig, combinedPDF, 'ContentType','vector', 'BackgroundColor','white', 'Append',true);
    end
    close(fig);

    % ---- Latency figure ----
    SMOOTH_W     = 1;
    MIN_ALONG_PX = 150;
    FIT_TRANGE   = [-200, 500];
    MIN_PAIRS    = 20;
    MIN_R2       = 0.4;
    pThresh      = 0.05;
    run(fullfile(scriptDir, 'plot_propagation_latency_along'));

    exportgraphics(fig, combinedPDF, 'ContentType','vector', 'BackgroundColor','white', 'Append',true);
    close(fig);
end

fprintf('\n\nAll done.\n');
fprintf('Individual PDFs  : %s\n', cfg.resultsDir);
fprintf('Combined PDF     : %s\n', combinedPDF);
fprintf('  Pages 1,3,5    : activity by tier x along (V1, V4, IT)\n');
fprintf('  Pages 2,4,6    : propagation latency     (V1, V4, IT)\n');
fprintf('\nOpen all_areas_publication.pdf in Adobe Illustrator to edit all figures.\n');
