% Analysing the RFs in the two monkeys

% clear all
% close all

%% ---- Dataset selection ----
% 'THINGS'      : THINGS dataset (pixel coords, converted to visual degrees)
% 'sn_contour'  : Sparse-noise contour estimates (already in visual degrees)
% 'sn_gaussian' : Sparse-noise Gaussian estimates (already in visual degrees)
if ~exist('Dataset', 'var')
    Dataset = 'THINGS';
end

% Areas to display: any subset of {'V1','V4','IT'}
if ~exist('AreasToPlot', 'var')
    AreasToPlot = {'V1','V4','IT'};
end

Monkey = 2; % (1=Nilson; 2= Figaro)
cfg = config_figaro();
cd(cfg.repoRoot);

%% ---- Monkey-specific paths and area indices ----
if Monkey == 1     %     --- Region indices Nilson ---
    V1 = 1:512;
    V4 = 513:768;
    IT = 769:1024;
    MonkeyName = "N";
    pixPerDeg  = 44.82;   % pixels per degree (THINGS only)
    thingsFile = resolve_rf_file(cfg, 'THINGS_RF1s_N.mat', 'Mr Nilson');
    snFile     = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\maureen_mapping\20250131_monkeyN_sparsenoise_RF.mat';
else               %     --- Region indices Figaro ---
    V1 = 1:512;
    IT = 513:832;
    V4 = 833:1024;
    MonkeyName = "F";
    pixPerDeg  = 38.05;   % pixels per degree (THINGS only)
    thingsFile = resolve_rf_file(cfg, 'THINGS_RF1s_F.mat', 'Figaro');
    snFile     = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\maureen_mapping\20240607_monkeyF_sparsenoise_RF.mat';
end

%% ---- Load RF data ----
switch Dataset
    case 'THINGS'
        k = 0.2;
        load(thingsFile);
        N = numel(all_centrex);
        fprintf('Loaded THINGS %s: N=%d\n', MonkeyName, N);
        V1 = V1(V1 <= N); V4 = V4(V4 <= N); IT = IT(IT <= N);
        x_vd  = all_centrex(:) / pixPerDeg;
        y_vd  = all_centrey(:) / pixPerDeg;
        sx_vd = all_szx(:)    / pixPerDeg;
        sy_vd = all_szy(:)    / pixPerDeg;
        bad = isnan(all_centrex(:));   % column vector, same shape as x_vd
        pixPerDeg_actual = pixPerDeg;
    case 'sn_contour'
        k = 1;
        S = load(snFile);
        SNR = S.SNR;
        N = numel(S.RF.centerx);
        fprintf('Loaded sn_contour %s: N=%d\n', MonkeyName, N);
        V1 = V1(V1 <= N); V4 = V4(V4 <= N); IT = IT(IT <= N);
        x_vd  = S.RF.centerx(:);
        y_vd  = S.RF.centery(:);
        sx_vd = S.RF.sizex(:);
        sy_vd = S.RF.sizey(:);
        pixPerDeg_actual = S.RF.pixperdeg;
        bad = false(N, 1);
        if isfield(S, 'SNR') && ~isempty(S.SNR)
            bad = nanmean(S.SNR, 2) < 0;
        end
    case 'sn_gaussian'
        k = 1;
        S = load(snFile);
        N = numel(S.RF.gauss_centerx);
        fprintf('Loaded sn_gaussian %s: N=%d\n', MonkeyName, N);
        V1 = V1(V1 <= N); V4 = V4(V4 <= N); IT = IT(IT <= N);
        x_vd  = S.RF.gauss_centerx(:);
        y_vd  = S.RF.gauss_centery(:);
        sx_vd = S.RF.sizex(:);
        sy_vd = S.RF.sizey(:);
        pixPerDeg_actual = S.RF.pixperdeg;
        bad = false(N, 1);
        if isfield(S, 'SNR') && ~isempty(S.SNR)
            bad = nanmean(S.SNR, 2) < 0;
        end
    otherwise
        error('RFs:UnknownDataset', ...
            'Dataset must be ''THINGS'', ''sn_contour'', or ''sn_gaussian''.');
end

fprintf('Using indices: V1=%d, V4=%d, IT=%d\n', numel(V1), numel(V4), numel(IT));

%% ---- Plot parameters ----                 % scale factor for RF box size (set to 2 for 2*sigma, etc.)
pad = 1;                  % padding (deg) around plot limits

% Colors (RGB)
cV1 = [0.20 0.45 0.90];   % V1 blue
cV4 = [0.90 0.45 0.20];   % V4 orange
cIT = [0.60 0.60 0.60];   % IT light gray (light)

% Rectangle styling
lw_V1 = 0.7;   edgeA_V1 = 0.30;  faceA_V1 = 0.03;
lw_V4 = 0.7;   edgeA_V4 = 0.25;  faceA_V4 = 0.025;
lw_IT = 0.4;   edgeA_IT = 0.12;  faceA_IT = 0.01;

% Center marker styling (make visible)
sV1 = 14;  aV1 = 0.25;
sV4 = 18;  aV4 = 0.30;
% (skip IT centers by default)

%% --- Data vectors ---
w = k * sx_vd;
h = k * sy_vd;

valid = isfinite(x_vd) & isfinite(y_vd) & isfinite(w) & isfinite(h) & w>0 & h>0;

fprintf('Valid RFs: %d / %d\n', sum(valid), numel(x_vd));
fprintf('x range: [%g %g] deg\n', min(x_vd(valid)), max(x_vd(valid)));
fprintf('y range: [%g %g] deg\n', min(y_vd(valid)), max(y_vd(valid)));
fprintf('w range: [%g %g] deg\n', min(w(valid)), max(w(valid)));
fprintf('h range: [%g %g] deg\n', min(h(valid)), max(h(valid)));

% Mark invalid entries (NaN-out rather than remove, to preserve indexing)
bad = bad | ~isfinite(x_vd) | ~isfinite(y_vd) | ~isfinite(w) | ~isfinite(h) | w<=0 | h<=0;
bad = bad | abs(x_vd) > 20 | abs(y_vd) > 20 | abs(w) > 20 | abs(h) > 20;   % reject implausible centers (> 20 deg)
x_vd(bad) = NaN; y_vd(bad) = NaN; w(bad) = NaN; h(bad) = NaN;

% Pixel-offset aliases for overlay scripts that expect x/y in pixels
x = x_vd * pixPerDeg_actual;
y = y_vd * pixPerDeg_actual;

%% --- Determine which area index sets to use for limits ---
plotIdx = [];
if ismember('V1', AreasToPlot), plotIdx = [plotIdx, V1]; end
if ismember('V4', AreasToPlot), plotIdx = [plotIdx, V4]; end
if ismember('IT', AreasToPlot), plotIdx = [plotIdx, IT]; end
plotIdx = plotIdx(plotIdx >= 1 & plotIdx <= numel(x_vd));

%% --- Figure setup ---
areaStr = strjoin(AreasToPlot, '+');
figure('Color','w'); hold on;
axis equal;
set(gca,'Box','off','TickDir','out','XGrid','off','YGrid','off','Layer','top');
xlabel('x (deg)'); ylabel('y (deg)');
title("RF locations — " + areaStr + " (" + Dataset + ") " + MonkeyName);

%% --- Draw rectangles (back to front) ---
if ismember('IT', AreasToPlot)
    draw_rf_rects(IT, x_vd, y_vd, w, h, cIT, edgeA_IT, faceA_IT, lw_IT);
end
if ismember('V4', AreasToPlot)
    draw_rf_rects(V4, x_vd, y_vd, w, h, cV4, edgeA_V4, faceA_V4, lw_V4);
end
if ismember('V1', AreasToPlot)
    draw_rf_rects(V1, x_vd, y_vd, w, h, cV1, edgeA_V1, faceA_V1, lw_V1);
end

%% --- Centers (more visible) ---
if ismember('V1', AreasToPlot)
    scatter(x_vd(V1), y_vd(V1), sV1, cV1, 'filled', ...
        'MarkerFaceAlpha', aV1, 'MarkerEdgeColor', 'k', 'MarkerEdgeAlpha', aV1);
end
if ismember('V4', AreasToPlot)
    scatter(x_vd(V4), y_vd(V4), sV4, cV4, 'filled', ...
        'MarkerFaceAlpha', aV4, 'MarkerEdgeColor', 'k', 'MarkerEdgeAlpha', aV4);
end

% Optional fixation cross at (0,0)
plot([-.5 .5], [0 0], 'k-', 'LineWidth', 1, 'HandleVisibility','off');
plot([0 0], [-.5 .5], 'k-', 'LineWidth', 1, 'HandleVisibility','off');

%% --- Limits (based only on plotted areas) ---
validPlot = false(size(x_vd));
validPlot(plotIdx) = isfinite(x_vd(plotIdx)) & isfinite(y_vd(plotIdx)) & ...
                     isfinite(w(plotIdx)) & isfinite(h(plotIdx)) & w(plotIdx)>0 & h(plotIdx)>0;

if any(validPlot)
    xmin = min(x_vd(validPlot) - w(validPlot)/2) - pad;
    xmax = max(x_vd(validPlot) + w(validPlot)/2) + pad;
    ymin = min(y_vd(validPlot) - h(validPlot)/2) - pad;
    ymax = max(y_vd(validPlot) + h(validPlot)/2) + pad;
    xlim([xmin xmax]); ylim([ymin ymax]);
end

%% --- Legend (only plotted areas) ---
legH = []; legL = {};
if ismember('IT', AreasToPlot)
    legH(end+1) = plot(nan, nan, '-', 'Color', cIT, 'LineWidth', 2);
    legL{end+1} = 'IT';
end
if ismember('V4', AreasToPlot)
    legH(end+1) = plot(nan, nan, '-', 'Color', cV4, 'LineWidth', 2);
    legL{end+1} = 'V4';
end
if ismember('V1', AreasToPlot)
    legH(end+1) = plot(nan, nan, '-', 'Color', cV1, 'LineWidth', 2);
    legL{end+1} = 'V1';
end
if ~isempty(legH)
    legend(legH, legL, 'Location','southeast');
end

%% ========================= Helper function (place at end) =========================
function draw_rf_rects(idx, x, y, w, h, col, edgeAlpha, faceAlpha, lw)
% Draw axis-aligned RF rectangles centered at (x,y) with width w and height h
% Skips NaNs to preserve original indexing.

for ii = 1:numel(idx)
    i = idx(ii);

    if i < 1 || i > numel(x)
        continue
    end
    if isnan(x(i)) || isnan(y(i)) || isnan(w(i)) || isnan(h(i))
        continue
    end

    rectangle('Position', [x(i)-w(i)/2, y(i)-h(i)/2, w(i), h(i)], ...
        'EdgeColor', [col edgeAlpha], ...
        'FaceColor', [col faceAlpha], ...
        'LineWidth', lw, ...
        'HandleVisibility','off');   % prevent rectangles from flooding legend
end
end

function rfPath = resolve_rf_file(cfg, fileName, monkeySubdir)
% Prefer repo-local data_mat, but allow legacy location under dataRoot.
candidates = { ...
    fullfile(cfg.priorDir, fileName), ...
    fullfile(cfg.dataRoot, monkeySubdir, fileName) ...
    };

rfPath = '';
for i = 1:numel(candidates)
    if exist(candidates{i}, 'file') == 2
        rfPath = candidates{i};
        return;
    end
end

error('RFs:MissingRFFile', ...
    ['Could not find %s. Checked:\n - %s\n - %s'], ...
    fileName, candidates{1}, candidates{2});
end
