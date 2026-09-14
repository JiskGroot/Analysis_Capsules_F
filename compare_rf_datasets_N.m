% compare_rf_datasets_N.m
%
% Compares three RF mapping datasets for monkey Nilson across V1 / V4 / IT:
%
%   THINGS    -- passive-viewing RF from THINGS natural images
%                Raw values are pixel offsets from screen centre.
%                Converted to degrees by dividing by pixperdeg (25.62 px/deg).
%
%   SN_cont   -- sparse-noise, contour-based RF fit
%                Values already in degrees.
%
%   SN_gauss  -- sparse-noise, Gaussian RF fit
%                Values in degrees; extreme outliers from failed fits are masked.
%
% Sections
%   1  Summary table (console)
%   2  Fig 1  Visual field scatter        (3 datasets x 3 areas)
%   3  Fig 2  Eccentricity distributions  (per area, grouped by dataset)
%   4  Fig 3  RF size distributions       (per area, grouped by dataset)
%   5  Fig 4  SN quality (SNR) by area
%   6  Load stimulus geometry + responses
%   7  Fig 5  RF overlay on example capsule stimulus
%   8  Fig 6  Target / Distractor / Background fractions across all stimuli
%   9  Fig 7  T-D figure-ground modulation per RF dataset   [optional, needs Tall tables]
%
% Edit the SETTINGS block to control what is computed.
%
% Coordinate conventions
%   pixel offset  :  x positive = rightward, y positive = upward
%                    screen centre = (0,0);  full frame = 1024 x 768 px
%   degrees       :  same sign convention, obtained by dividing pixel offsets by pixperdeg

% ======================================================================
%  SETTINGS
% ======================================================================
clearvars; close all; clc;

repoRoot = fileparts(mfilename('fullpath'));
addpath(repoRoot);
addpath(genpath(fullfile(repoRoot, 'analyses')));
addpath(genpath(fullfile(repoRoot, 'core')));
addpath(genpath(fullfile(repoRoot, 'utils')));

cfg = config();

% --- Outlier threshold applied to all datasets (degrees) ---
MAX_ECC_DEG  = 12;

% --- Example capsule stimulus used in Fig 5 ---
STIM_EXAMPLE = 139;

% --- T-D analysis (Sec 9, Fig 7) requires Tall stimulus-RF assignment tables.
%     Pre-saved files are loaded automatically when they exist.
%     Set BUILD_TALL = true to build any missing tables (~2-4 min each).
%     THINGS V1 is pre-computed in Tall_V1_lines_N.mat.
%     V4, IT, and all SN datasets need building. ---
BUILD_TALL = false;
SAVE_TALL  = true;

% --- Tall table file registry: {filepath, variable_name_in_file}
%     Index: [dataset=1..3] x [area=1..3] packed as (d-1)*3 + a ---
TALL_DIR = fullfile(cfg.resultsRoot, 'results');
TALL_REG = { ...
    fullfile(TALL_DIR,'Tall_V1_lines_N.mat'),    'Tall_V1'; ...  % THINGS  V1 (pre-built)
    fullfile(TALL_DIR,'Tall_V4_things_N.mat'),   'Tall_V4'; ...  % THINGS  V4
    fullfile(TALL_DIR,'Tall_IT_things_N.mat'),   'Tall_IT'; ...  % THINGS  IT
    fullfile(TALL_DIR,'Tall_V1_sn_cont_N.mat'),  'Tall_V1'; ...  % SN cont V1
    fullfile(TALL_DIR,'Tall_V4_sn_cont_N.mat'),  'Tall_V4'; ...  % SN cont V4
    fullfile(TALL_DIR,'Tall_IT_sn_cont_N.mat'),  'Tall_IT'; ...  % SN cont IT
    fullfile(TALL_DIR,'Tall_V1_sn_gauss_N.mat'), 'Tall_V1'; ...  % SN gauss V1
    fullfile(TALL_DIR,'Tall_V4_sn_gauss_N.mat'), 'Tall_V4'; ...  % SN gauss V4
    fullfile(TALL_DIR,'Tall_IT_sn_gauss_N.mat'), 'Tall_IT'; ...  % SN gauss IT
};

% ======================================================================
%  LOAD RF DATASETS
% ======================================================================
fprintf('Loading RF datasets...\n');

%% Dataset 1: THINGS RF
things_file = fullfile(cfg.matRoot, 'data', 'data_mat', 'THINGS_RF1s_N.mat');
tmp = load(things_file, 'all_centrex', 'all_centrey', 'all_szx', 'all_szy');
th_x_px   = tmp.all_centrex(:);    % pixel offsets from screen centre
th_y_px   = tmp.all_centrey(:);
th_szx_px = tmp.all_szx(:);        % 1-sigma RF width in pixels
th_szy_px = tmp.all_szy(:);

%% Datasets 2 and 3: Sparse-noise RF
sn_file = fullfile(cfg.resultsRoot, 'maureen_mapping', '20250131_monkeyN_sparsenoise_RF.mat');
tmp = load(sn_file, 'RF', 'SNR', 'pixperdeg');
ppd_sn = tmp.RF.pixperdeg;          % 25.62 px/deg  (used to convert SN deg -> pixels)
sn_SNR = tmp.SNR(:);                % quality metric [0..~1.2]; same for cont and gauss

% Contour fit (already in visual degrees)
sn_cont_x_deg   = tmp.RF.centerx(:);
sn_cont_y_deg   = tmp.RF.centery(:);
sn_cont_szx_deg = tmp.RF.sizex(:);
sn_cont_szy_deg = tmp.RF.sizey(:);

% Gaussian fit (visual degrees; params_pix cols 3-4 are sigma in pixels)
sn_gauss_x_deg   = tmp.RF.gauss_centerx(:);
sn_gauss_y_deg   = tmp.RF.gauss_centery(:);
sn_gauss_szx_deg = tmp.RF.params_pix(:,3) ./ ppd_sn;
sn_gauss_szy_deg = tmp.RF.params_pix(:,4) ./ ppd_sn;

% ======================================================================
%  STANDARDISE: convert THINGS to degrees, SN to pixel offsets
%
%  THINGS all_centrex/y are pixel offsets from screen centre.
%  The THINGS stimulus was displayed at 44.82 px/deg for Nilson --
%  a different screen/distance setup than the sparse-noise session.
%  Dividing by ppd_things gives visual degrees for display/comparison.
%  The raw pixel values are passed unchanged to rf_table_target_distractor.
%
%  SN values are already in visual degrees.
%  Multiplying by ppd_sn (from the SN file) gives pixel offsets for the
%  stimulus analysis, which was recorded at the SN screen geometry.
% ======================================================================
ppd_things = 44.82;    % THINGS session px/deg for Nilson

th_x_deg   = th_x_px   ./ ppd_things;
th_y_deg   = th_y_px   ./ ppd_things;
th_szx_deg = th_szx_px ./ ppd_things;
th_szy_deg = th_szy_px ./ ppd_things;

% Pixel-offset versions of SN (used by rf_table_target_distractor)
sn_cont_x_px  = sn_cont_x_deg  .* ppd_sn;
sn_cont_y_px  = sn_cont_y_deg  .* ppd_sn;
sn_gauss_x_px = sn_gauss_x_deg .* ppd_sn;
sn_gauss_y_px = sn_gauss_y_deg .* ppd_sn;

% Validity masks: finite, within eccentricity bound, positive size
ecc_th    = sqrt(th_x_deg.^2    + th_y_deg.^2);
ecc_cont  = sqrt(sn_cont_x_deg.^2  + sn_cont_y_deg.^2);
ecc_gauss = sqrt(sn_gauss_x_deg.^2 + sn_gauss_y_deg.^2);

valid_th = isfinite(th_x_deg) & isfinite(th_y_deg) & ecc_th <= MAX_ECC_DEG & ...
    isfinite(th_szx_deg) & th_szx_deg > 0 & isfinite(th_szy_deg) & th_szy_deg > 0;

valid_sn_cont = isfinite(sn_cont_x_deg) & isfinite(sn_cont_y_deg) & ...
    ecc_cont <= MAX_ECC_DEG & ...
    isfinite(sn_cont_szx_deg) & sn_cont_szx_deg > 0 & ...
    isfinite(sn_cont_szy_deg) & sn_cont_szy_deg > 0;

valid_sn_gauss = isfinite(sn_gauss_x_deg) & isfinite(sn_gauss_y_deg) & ...
    ecc_gauss <= MAX_ECC_DEG & ...
    isfinite(sn_gauss_szx_deg) & sn_gauss_szx_deg > 0 & ...
    isfinite(sn_gauss_szy_deg) & sn_gauss_szy_deg > 0;

% ======================================================================
%  AREA INDICES  (Nilson array layout)
% ======================================================================
V1_idx = 1:512;
V4_idx = 513:768;
IT_idx = 769:1024;

area_names  = {'V1', 'V4', 'IT'};
area_ranges = {V1_idx, V4_idx, IT_idx};
area_clrs   = {[0.20 0.45 0.90]; ...   % V1 blue
               [0.90 0.45 0.20]; ...   % V4 orange
               [0.50 0.50 0.50]};      % IT gray

% Dataset struct array: all shared variables, easy to loop over
% k_rect: scale factor for RF rectangle display (matches RFs.m convention:
%   0.2 for THINGS because all_szx is large-scale pixel-derived;
%   1.0 for SN because sizex is already 1-sigma in degrees)
DS(1) = struct('label','THINGS', ...
    'x_deg',  th_x_deg,       'y_deg',  th_y_deg, ...
    'szx_deg',th_szx_deg,     'szy_deg',th_szy_deg, ...
    'valid',  valid_th, ...
    'x_px',   th_x_px,        'y_px',   th_y_px, ...
    'quality',nan(size(th_x_deg)), ...
    'k_rect', 0.2);
DS(2) = struct('label','SN cont', ...
    'x_deg',  sn_cont_x_deg,   'y_deg',  sn_cont_y_deg, ...
    'szx_deg',sn_cont_szx_deg, 'szy_deg',sn_cont_szy_deg, ...
    'valid',  valid_sn_cont, ...
    'x_px',   sn_cont_x_px,    'y_px',   sn_cont_y_px, ...
    'quality',sn_SNR, ...
    'k_rect', 1.0);
DS(3) = struct('label','SN gauss', ...
    'x_deg',  sn_gauss_x_deg,   'y_deg',  sn_gauss_y_deg, ...
    'szx_deg',sn_gauss_szx_deg, 'szy_deg',sn_gauss_szy_deg, ...
    'valid',  valid_sn_gauss, ...
    'x_px',   sn_gauss_x_px,    'y_px',   sn_gauss_y_px, ...
    'quality',sn_SNR, ...
    'k_rect', 1.0);

nDS       = numel(DS);
DS_colors = {[0.15 0.45 0.80], [0.90 0.40 0.10], [0.35 0.72 0.35]};
DS_labels = {'THINGS', 'SN cont', 'SN gauss'};

% ======================================================================
%  SECTION 1: Console summary table
% ======================================================================
fprintf('\n=== RF Dataset Comparison: Monkey Nilson ===\n');
fprintf('%-11s %-5s  %7s  %8s  %8s  %10s\n', ...
    'Dataset','Area','N_valid','Med ecc','Med size','Med SNR');
fprintf('%s\n', repmat('-',1,56));
for d = 1:nDS
    for a = 1:3
        idx = area_ranges{a};
        v   = DS(d).valid(idx);
        xv  = DS(d).x_deg(idx(v));
        yv  = DS(d).y_deg(idx(v));
        ecc = sqrt(xv.^2 + yv.^2);
        sz  = sqrt(DS(d).szx_deg(idx(v)) .* DS(d).szy_deg(idx(v)));
        q   = DS(d).quality(idx(v));
        fprintf('%-11s %-5s  %7d  %8.2f  %8.2f  %10.3f\n', ...
            DS(d).label, area_names{a}, sum(v), ...
            median(ecc,'omitnan'), median(sz,'omitnan'), median(q,'omitnan'));
    end
    if d < nDS, fprintf('%s\n', repmat('-',1,56)); end
end
fprintf('\n(ecc and size in degrees; size = geom mean sigma)\n\n');

% ======================================================================
%  SECTION 2: Fig 1 -- Visual field RF map  (3 datasets x 3 areas)
%
%  Matches the style of RFs.m: rectangles for each RF sized by k*sigma,
%  with centre dots on top. Axes auto-scale to data (like RFs.m), so
%  THINGS (compact, ~0-4 deg) and SN (spread, ~0-14 deg) are both
%  legible without one squishing the other into a corner.
% ======================================================================
fprintf('Plotting Fig 1: Visual field RF map...\n');

fig1 = figure('Name','RF comparison: visual field', 'Color','w', ...
    'Position',[30 30 1200 820]);
th_ring   = linspace(0, 2*pi, 300);
ecc_rings = [2, 5, 10];
pad_deg   = 0.5;   % axis padding around data extent

for d = 1:nDS
    k = DS(d).k_rect;   % 0.2 for THINGS, 1.0 for SN

    for a = 1:3
        ax = subplot(nDS, 3, (d-1)*3 + a);
        hold(ax, 'on');

        idx  = area_ranges{a};
        allx = DS(d).x_deg(idx);
        ally = DS(d).y_deg(idx);
        allw = k .* DS(d).szx_deg(idx);   % displayed half-width
        allh = k .* DS(d).szy_deg(idx);
        v    = DS(d).valid(idx) & allw > 0 & allh > 0;

        xv = allx(v);  yv = ally(v);
        wv = allw(v);  hv = allh(v);

        % Auto-scale limits from data + padding (matches RFs.m)
        if any(v)
            xl = [min(xv - wv/2) - pad_deg,  max(xv + wv/2) + pad_deg];
            yl = [min(yv - hv/2) - pad_deg,  max(yv + hv/2) + pad_deg];
        else
            xl = [-1 1];  yl = [-1 1];
        end

        % Eccentricity guide rings (only those visible in the axis range)
        for r = ecc_rings
            if r < max(abs([xl yl])) + 1
                plot(ax, r*cos(th_ring), r*sin(th_ring), '-', ...
                    'Color',[0.82 0.82 0.82], 'LineWidth',0.5, 'HandleVisibility','off');
            end
        end
        % Fixation cross
        cs = min(abs([xl yl])) * 0.15;
        plot(ax,[-cs cs],[0 0],'k-','LineWidth',0.8,'HandleVisibility','off');
        plot(ax,[0 0],[-cs cs],'k-','LineWidth',0.8,'HandleVisibility','off');

        % RF rectangles (back to front: IT, V4, V1)
        col  = area_clrs{a};
        draw_rf_rects(ax, xv, yv, wv, hv, col, 0.28, 0.04, 0.7);

        % Centre dots on top
        scatter(ax, xv, yv, 10, col, 'filled', ...
            'MarkerFaceAlpha',0.55, 'MarkerEdgeAlpha',0, 'HandleVisibility','off');

        axis(ax,'equal');
        xlim(ax, xl);  ylim(ax, yl);
        set(ax,'Box','off','TickDir','out','FontSize',8);

        if d == nDS
            xlabel(ax,'x (deg)','FontSize',9);
        end
        if a == 1
            ylabel(ax,[DS(d).label '  y (deg)'],'FontWeight','bold','FontSize',9);
        end

        ecc_med = median(sqrt(xv.^2 + yv.^2),'omitnan');
        if d == 1
            title(ax,sprintf('%s  N=%d  ecc=%.1f°', area_names{a},sum(v),ecc_med), ...
                'FontSize',9,'Color',col);
        else
            title(ax,sprintf('N=%d  ecc=%.1f°',sum(v),ecc_med), ...
                'FontSize',9,'Color',col);
        end
    end
end
sgtitle('Visual field RF map by dataset and area — rectangles = k*\sigma (Nilson)', ...
    'FontSize',12,'FontWeight','bold');

% ======================================================================
%  SECTION 3: Fig 2 -- Eccentricity distributions
% ======================================================================
fprintf('Plotting Fig 2: Eccentricity distributions...\n');

fig2 = figure('Name','RF comparison: eccentricity','Color','w',...
    'Position',[50 50 860 300]);
for a = 1:3
    ax = subplot(1,3,a);
    hold(ax,'on');
    ecc_data = cell(1,nDS);
    for d = 1:nDS
        idx = area_ranges{a};
        v   = DS(d).valid(idx);
        xv  = DS(d).x_deg(idx(v));
        yv  = DS(d).y_deg(idx(v));
        ecc_data{d} = sqrt(xv.^2 + yv.^2);
    end
    plot_grouped_boxes(ax, ecc_data, DS_colors);
    set(ax,'XTick',1:nDS,'XTickLabel',DS_labels,'Box','off','TickDir','out','FontSize',8);
    title(ax, area_names{a}, 'FontSize',11, 'Color',area_clrs{a});
    if a == 1, ylabel(ax,'Eccentricity (deg)','FontSize',9); end
end
sgtitle('RF eccentricity by dataset and area','FontSize',11,'FontWeight','bold');

% ======================================================================
%  SECTION 4: Fig 3 -- RF size distributions
% ======================================================================
fprintf('Plotting Fig 3: RF size distributions...\n');

fig3 = figure('Name','RF comparison: size','Color','w',...
    'Position',[70 70 860 300]);
for a = 1:3
    ax = subplot(1,3,a);
    hold(ax,'on');
    sz_data = cell(1,nDS);
    for d = 1:nDS
        idx = area_ranges{a};
        v   = DS(d).valid(idx);
        szx = DS(d).szx_deg(idx(v));
        szy = DS(d).szy_deg(idx(v));
        sz_data{d} = sqrt(szx .* szy);    % geometric mean sigma
    end
    plot_grouped_boxes(ax, sz_data, DS_colors);
    set(ax,'XTick',1:nDS,'XTickLabel',DS_labels,'Box','off','TickDir','out','FontSize',8);
    title(ax, area_names{a}, 'FontSize',11, 'Color',area_clrs{a});
    if a == 1, ylabel(ax,'RF size: geom mean \sigma (deg)','FontSize',9); end
end
sgtitle('RF size (geom mean sigma) by dataset and area','FontSize',11,'FontWeight','bold');

% ======================================================================
%  SECTION 5: Fig 4 -- SN quality (SNR) by area
% ======================================================================
fprintf('Plotting Fig 4: Sparse-noise SNR...\n');

fig4 = figure('Name','RF comparison: SN quality','Color','w',...
    'Position',[90 90 560 300]);
for a = 1:3
    ax = subplot(1,3,a);
    hold(ax,'on');
    snr_data = cell(1,2);
    for d = 2:3      % SN datasets only (THINGS has no test-retest corr)
        idx = area_ranges{a};
        v   = DS(d).valid(idx);
        snr_data{d-1} = DS(d).quality(idx(v));
    end
    plot_grouped_boxes(ax, snr_data, DS_colors(2:3));
    set(ax,'XTick',1:2,'XTickLabel',{'SN cont','SN gauss'},...
        'Box','off','TickDir','out','FontSize',8);
    title(ax, area_names{a}, 'FontSize',11, 'Color',area_clrs{a});
    if a == 1, ylabel(ax,'Sparse-noise SNR','FontSize',9); end
end
sgtitle('Sparse-noise SNR by area (quality of RF estimate)','FontSize',11,'FontWeight','bold');

% ======================================================================
%  SECTION 6: Load stimulus geometry + response data
% ======================================================================
fprintf('Loading stimulus geometry and neural response data...\n');

LogDir  = cfg.logsDir;
StimDir = cfg.stimDir;

load(fullfile(LogDir,'ObjAtt_lines_monkeyN_20220201_B1.mat'), 'ALLCOORDS');
load(fullfile(LogDir,'RTAB384.mat'), 'RTAB384');   % 384 x 8; col 7 = widthPx, col 8 = colour
ALLTAB = RTAB384;

% Response data: R.meanAct [1024 x 384 x 3], bins [-200,0], [40,240], [300,500] ms
load(fullfile(cfg.matRoot,'data','data_mat','SNR_capsules_N_d12.mat'), 'R');

BIN_BASE = 1;   % [-200  0] ms (baseline)
BIN_EARLY = 2;  % [  40 240] ms (early response)
BIN_LATE  = 3;  % [ 300 500] ms (late / attention window)

% ======================================================================
%  SECTION 7: Fig 5 -- RF centres overlaid on example capsule stimulus
% ======================================================================
fprintf('Plotting Fig 5: RF overlay on stimulus %d...\n', STIM_EXAMPLE);

col_target = [0.10 0.45 0.90];
col_distr  = [0.90 0.15 0.15];
col_bg     = [0.65 0.65 0.65];

bmp_file = fullfile(StimDir, sprintf('%03d.bmp', STIM_EXAMPLE));
I_stim   = imread(bmp_file);

fig5 = figure('Name','RF overlay on example stimulus','Color','w',...
    'Position',[110 110 1200 400]);

for d = 1:nDS
    ax = subplot(1,nDS,d);
    imshow(I_stim,'Parent',ax);
    hold(ax,'on');
    axis(ax,'image');

    try
        T_all = rf_table_target_distractor(ALLCOORDS, ALLTAB, STIM_EXAMPLE, ...
            DS(d).x_px, DS(d).y_px);
        asg = string(T_all.assignment);

        for a = 1:3
            idx = area_ranges{a};
            ms  = 7 - a*1.5;   % V1 larger dots, IT smaller
            is_t = asg(idx) == "target";
            is_d = asg(idx) == "distractor";
            is_b = asg(idx) == "background";
            if any(is_t)
                scatter(ax, T_all.x_px(idx(is_t)), T_all.y_px(idx(is_t)), ms, ...
                    col_target,'filled','MarkerFaceAlpha',0.75,...
                    'MarkerEdgeColor',area_clrs{a},'MarkerEdgeAlpha',0.4,...
                    'HandleVisibility','off');
            end
            if any(is_d)
                scatter(ax, T_all.x_px(idx(is_d)), T_all.y_px(idx(is_d)), ms, ...
                    col_distr,'filled','MarkerFaceAlpha',0.75,...
                    'MarkerEdgeColor',area_clrs{a},'MarkerEdgeAlpha',0.4,...
                    'HandleVisibility','off');
            end
            if any(is_b)
                scatter(ax, T_all.x_px(idx(is_b)), T_all.y_px(idx(is_b)), max(ms-1,3), ...
                    col_bg,'filled','MarkerFaceAlpha',0.2,'MarkerEdgeAlpha',0,...
                    'HandleVisibility','off');
            end
        end

        n_t = sum(asg == "target");
        n_d = sum(asg == "distractor");
        n_b = sum(asg == "background");
        title_str = sprintf('%s\nT=%d  D=%d  BG=%d', DS(d).label, n_t, n_d, n_b);
    catch ME
        title_str = sprintf('%s\n[error: %s]', DS(d).label, ME.message);
    end
    title(ax, title_str, 'FontSize',9);

    if d == 1
        h_t = plot(nan,nan,'o','MarkerFaceColor',col_target,'MarkerEdgeColor','none','MarkerSize',5);
        h_d = plot(nan,nan,'o','MarkerFaceColor',col_distr, 'MarkerEdgeColor','none','MarkerSize',5);
        h_b = plot(nan,nan,'o','MarkerFaceColor',col_bg,    'MarkerEdgeColor','none','MarkerSize',5);
        legend(ax,[h_t h_d h_b],{'Target arm','Distr arm','Background'},...
            'Location','southwest','FontSize',7,'Box','off');
    end
end
sgtitle(sprintf('RF centres on stim %d  (V1=blue, V4=orange, IT=gray tint)',STIM_EXAMPLE),...
    'FontSize',11,'FontWeight','bold');

% ======================================================================
%  SECTION 8: Fig 6 -- T/D/BG fractions across all stimuli  [needs Tall]
%  SECTION 9: Fig 7 -- T-D modulation per RF dataset          [needs Tall]
% ======================================================================

% Load or (if BUILD_TALL=true) build Tall tables: Tall_cell{d,a}
Tall_cell = load_or_build_tall(DS, area_ranges, area_names, ...
    TALL_REG, ALLCOORDS, ALLTAB, BUILD_TALL, SAVE_TALL);

% Check how many datasets x areas are available
n_avail = sum(cellfun(@(c) ~isempty(c), Tall_cell(:)));
if n_avail == 0
    fprintf('\nNo Tall tables available -- skipping Figs 6 & 7.\n');
    fprintf('Set BUILD_TALL = true in the SETTINGS block to compute them.\n\n');
else
    %% Fig 6 -- T/D/BG fractions
    fprintf('Plotting Fig 6: T/D/BG fractions across all stimuli...\n');

    frac = compute_tdb_fractions(Tall_cell, area_ranges);

    fig6 = figure('Name','T-D-BG fractions','Color','w',...
        'Position',[130 130 880 380]);
    for a = 1:3
        ax = subplot(1,3,a);
        hold(ax,'on');
        data_bar = squeeze(frac(a,:,:));   % [nDS x 3]
        b = bar(ax, data_bar, 'stacked');
        b(1).FaceColor = col_target;
        b(2).FaceColor = col_distr;
        b(3).FaceColor = col_bg;
        set(ax,'XTick',1:nDS,'XTickLabel',DS_labels,...
            'Box','off','TickDir','out','FontSize',8,'YLim',[0 1]);
        title(ax, area_names{a}, 'FontSize',11,'Color',area_clrs{a});
        if a == 1
            ylabel(ax,'Fraction of sites','FontSize',9);
            legend(ax, b, {'Target arm','Distractor arm','Background'},...
                'Location','northeast','FontSize',7,'Box','off');
        end
        % Annotate bars with percentages
        for d = 1:nDS
            if isnan(frac(a,d,1)), continue; end
            text(ax,d, frac(a,d,1)/2, sprintf('%.0f%%',100*frac(a,d,1)),...
                'HorizontalAlignment','center','FontSize',6,'Color','w');
            yD = frac(a,d,1) + frac(a,d,2)/2;
            text(ax,d,yD, sprintf('%.0f%%',100*frac(a,d,2)),...
                'HorizontalAlignment','center','FontSize',6,'Color','w');
        end
    end
    sgtitle('Fraction on target arm / distractor arm / background (all 384 stim)',...
        'FontSize',11,'FontWeight','bold');

    %% Fig 7 -- T-D modulation
    fprintf('Plotting Fig 7: T-D modulation by RF dataset...\n');

    TD = compute_td_per_dataset(Tall_cell, R, area_ranges, BIN_LATE, BIN_BASE);

    fig7 = figure('Name','T-D modulation by RF dataset','Color','w',...
        'Position',[150 150 980 560]);

    for a = 1:3
        % Box distributions (top row)
        ax_box = subplot(2,3,a);
        hold(ax_box,'on');
        td_data = cell(1,nDS);
        for d = 1:nDS
            if ~isempty(TD{d,a})
                td_data{d} = TD{d,a}(isfinite(TD{d,a}));
            else
                td_data{d} = [];
            end
        end
        plot_grouped_boxes(ax_box, td_data, DS_colors);
        yline(ax_box, 0, 'k--', 'LineWidth',0.8, 'HandleVisibility','off');
        set(ax_box,'XTick',1:nDS,'XTickLabel',DS_labels,...
            'Box','off','TickDir','out','FontSize',8);
        title(ax_box, area_names{a}, 'FontSize',11,'Color',area_clrs{a});
        if a == 1
            ylabel(ax_box,'T-D (norm units, late window)','FontSize',9);
        end

        % Cumulative distributions (bottom row)
        ax_cdf = subplot(2,3,a+3);
        hold(ax_cdf,'on');
        for d = 1:nDS
            vals = sort(td_data{d});
            if isempty(vals), continue; end
            cdf = (1:numel(vals)) ./ numel(vals);
            plot(ax_cdf, vals, cdf, '-', 'Color',DS_colors{d}, 'LineWidth',1.5);
        end
        xline(ax_cdf, 0, 'k--', 'LineWidth',0.8);
        set(ax_cdf,'Box','off','TickDir','out','FontSize',8);
        xlabel(ax_cdf,'T-D','FontSize',9);
        if a == 1
            ylabel(ax_cdf,'Cumulative fraction','FontSize',9);
            legend(ax_cdf, DS_labels, 'Location','southeast','FontSize',7,'Box','off');
        end
    end
    sgtitle('Per-site T-D modulation: distributions (top) and CDFs (bottom)',...
        'FontSize',12,'FontWeight','bold');
end

fprintf('\n=== Done ===\n');

% ======================================================================
%  LOCAL HELPER FUNCTIONS
% ======================================================================

function draw_rf_rects(ax, x, y, w, h, col, edgeAlpha, faceAlpha, lw)
% Draw axis-aligned RF rectangles centred at (x,y) with full-widths w, h.
% Matches the draw_rf_rects helper in RFs.m.
for i = 1:numel(x)
    if isnan(x(i)) || isnan(y(i)) || isnan(w(i)) || isnan(h(i)), continue; end
    rectangle(ax, 'Position',[x(i)-w(i)/2, y(i)-h(i)/2, w(i), h(i)], ...
        'EdgeColor',[col edgeAlpha], 'FaceColor',[col faceAlpha], ...
        'LineWidth',lw, 'HandleVisibility','off');
end
end


function plot_grouped_boxes(ax, data_cells, colors)
% Draw one notched box (10-90th pct whiskers) per cell, centred at 1..N.
n = numel(data_cells);
for d = 1:n
    v = data_cells{d};
    if isempty(v), continue; end
    v = v(isfinite(v));
    if numel(v) < 5, continue; end

    q  = quantile(v, [0.10 0.25 0.50 0.75 0.90]);
    col = colors{d};
    bw  = 0.35;    % half box width

    % IQR box
    fill(ax, d + bw*[-1 1 1 -1 -1], q([2 2 4 4 2]), col, ...
        'FaceAlpha',0.22, 'EdgeColor',col, 'LineWidth',1.2, ...
        'HandleVisibility','off');
    % Median
    plot(ax, d + bw*[-1 1], q([3 3]), '-', 'Color',col, 'LineWidth',2.0, ...
        'HandleVisibility','off');
    % Whiskers (10th-90th pct)
    plot(ax, [d d], q(1:2), '-', 'Color',col, 'LineWidth',1.0, 'HandleVisibility','off');
    plot(ax, [d d], q(4:5), '-', 'Color',col, 'LineWidth',1.0, 'HandleVisibility','off');
    plot(ax, d + 0.10*[-1 1], q([1 1]), '-', 'Color',col, 'LineWidth',1.0, 'HandleVisibility','off');
    plot(ax, d + 0.10*[-1 1], q([5 5]), '-', 'Color',col, 'LineWidth',1.0, 'HandleVisibility','off');
end
xlim(ax,[0.5 n+0.5]);
end


function Tall_cell = load_or_build_tall(DS, area_ranges, area_names, ...
    TALL_REG, ALLCOORDS, ALLTAB, build_flag, save_flag)
% Load pre-saved Tall tables (or build them if build_flag=true and absent).
% Returns Tall_cell{d, a} (d=dataset 1..3, a=area 1..3).
% TALL_REG row index = (d-1)*3 + a.

nDS    = numel(DS);
nAreas = numel(area_ranges);
Tall_cell = cell(nDS, nAreas);

for d = 1:nDS
    for a = 1:nAreas
        reg_idx   = (d-1)*nAreas + a;
        fpath     = TALL_REG{reg_idx, 1};
        varname   = TALL_REG{reg_idx, 2};

        if exist(fpath,'file') == 2
            % Try to load the expected variable
            w = whos('-file', fpath);
            vnames_in_file = {w.name};
            if ismember(varname, vnames_in_file)
                fprintf('  Loading %s (%s %s)...\n', ...
                    fpath, DS(d).label, area_names{a});
                S = load(fpath, varname);
                Tall_cell{d,a} = S.(varname);
            else
                fprintf('  WARNING: %s exists but lacks variable ''%s''. Skipping.\n', ...
                    fpath, varname);
            end
        elseif build_flag
            fprintf('  Building Tall: %s %s (~2-3 min)...\n', DS(d).label, area_names{a});
            idx  = area_ranges{a};
            x_rf = DS(d).x_px(idx);
            y_rf = DS(d).y_px(idx);

            Tall_cell{d,a} = build_all_stim_tables(ALLCOORDS, ALLTAB, x_rf, y_rf);

            if save_flag
                Tvar = Tall_cell{d,a};  %#ok<NASGU>
                eval(sprintf('%s = Tvar;', varname));
                save(fpath, varname);
                fprintf('  Saved to: %s\n', fpath);
            end
        else
            fprintf('  Tall not found: %s\n  -> Set BUILD_TALL=true to compute.\n', fpath);
        end
    end
end
end


function frac = compute_tdb_fractions(Tall_cell, area_ranges)
% frac(a, d, 1:3) = mean fractions [target, distractor, background]
% averaged over all 384 stimuli and all sites in the area.
nDS    = size(Tall_cell,1);
nAreas = size(Tall_cell,2);
frac   = nan(nAreas, nDS, 3);

for d = 1:nDS
    for a = 1:nAreas
        T = Tall_cell{d,a};
        if isempty(T), continue; end
        idx  = area_ranges{a};
        nSt  = numel(T);
        ct = 0; cd = 0; cb = 0; tot = 0;
        for s = 1:nSt
            if isempty(T(s).T) || ~istable(T(s).T), continue; end
            if height(T(s).T) < max(idx), continue; end
            asg = string(T(s).T.assignment(idx));
            ct  = ct  + sum(asg == "target");
            cd  = cd  + sum(asg == "distractor");
            cb  = cb  + sum(asg == "background");
            tot = tot + numel(idx);
        end
        if tot > 0
            frac(a,d,1) = ct / tot;
            frac(a,d,2) = cd / tot;
            frac(a,d,3) = cb / tot;
        end
    end
end
end


function TD = compute_td_per_dataset(Tall_cell, R, area_ranges, bin_late, bin_base)
% Per-site T-D (baseline-corrected) in late window.
% TD{d,a} vector, one value per site in area_ranges{a}.
%
% T-D(i) = [mean_late(target stim) - mean_base(target stim)]
%         - [mean_late(distr stim)  - mean_base(distr stim)]
%
% Sites with < 5 target or distractor assignments get NaN.

MIN_N  = 5;
nDS    = size(Tall_cell,1);
nAreas = size(Tall_cell,2);
TD     = cell(nDS, nAreas);

for d = 1:nDS
    for a = 1:nAreas
        T = Tall_cell{d,a};
        if isempty(T), TD{d,a} = []; continue; end
        idx    = area_ranges{a};
        nSites = numel(idx);
        nSt    = numel(T);

        sL_t = zeros(nSites,1);  nT = zeros(nSites,1);
        sL_d = zeros(nSites,1);  nD = zeros(nSites,1);
        sB_t = zeros(nSites,1);
        sB_d = zeros(nSites,1);

        for s = 1:nSt
            if isempty(T(s).T) || ~istable(T(s).T), continue; end
            if height(T(s).T) < max(idx), continue; end
            asg  = string(T(s).T.assignment(idx));
            is_t = asg == "target";
            is_d = asg == "distractor";
            rL   = double(R.meanAct(idx, s, bin_late));
            rB   = double(R.meanAct(idx, s, bin_base));

            sL_t(is_t) = sL_t(is_t) + rL(is_t);
            sB_t(is_t) = sB_t(is_t) + rB(is_t);
            sL_d(is_d) = sL_d(is_d) + rL(is_d);
            sB_d(is_d) = sB_d(is_d) + rB(is_d);
            nT(is_t)   = nT(is_t) + 1;
            nD(is_d)   = nD(is_d) + 1;
        end

        meanL_t = sL_t ./ max(nT,1);  meanB_t = sB_t ./ max(nT,1);
        meanL_d = sL_d ./ max(nD,1);  meanB_d = sB_d ./ max(nD,1);

        td = (meanL_t - meanB_t) - (meanL_d - meanB_d);
        td(nT < MIN_N | nD < MIN_N) = NaN;
        TD{d,a} = td;
    end
end
end
