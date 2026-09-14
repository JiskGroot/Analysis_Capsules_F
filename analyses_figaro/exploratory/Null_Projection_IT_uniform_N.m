% Null_Projection_IT_uniform_N.m
% Nilson: replaces actual IT RF positions with a uniform pixel grid over the
% screen, then runs the same arm-projection math as Null_Projection_IT_N.m.
%
% Purpose: isolate whether the clustering in the null projection comes from
% the IT RF distribution (many RFs near GC arm locations) or from the
% projection math itself (collapsing stimulus frames onto one canonical
% frame creates density at the arm loci regardless of RF positions).
%
% Background-arc classification excluded here; only target and distractor
% arm regions are used so the test is as clean as possible.

repoRoot = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
addpath(repoRoot);
addpath(genpath(fullfile(repoRoot, 'analyses_figaro')));
addpath(genpath(fullfile(repoRoot, 'core')));
addpath(genpath(fullfile(repoRoot, 'utils')));

cfg       = config();
ExStim    = 38;
BinSizePx = 15;
SmoothSig = 1.5;
AlphaMax  = 0.75;
GridStep  = 20;   % pixels between uniform grid points (smaller = finer, slower)

W = 1024; H = 768;
toPx = @(q) [q(1) + W/2, H/2 - q(2)];

%% ---- Load geometry ----
Sgeo      = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'));
ALLCOORDS = Sgeo.ALLCOORDS;
ALLTAB    = Sgeo.ALLTAB;
Tall_IT   = Sgeo.Tall_IT;
nStim     = numel(Tall_IT);

%% ---- Example-stimulus frame (same as Null_Projection_IT_N) ----
fn   = sprintf('stim_%d', ExStim);
s_px = toPx(double(ALLCOORDS.(fn).s(:))');
tT   = toPx(double(ALLCOORDS.(fn).t_fig(:))');
tD   = toPx(double(ALLCOORDS.(fn).t_back(:))');
uT   = (tT - s_px) / norm(tT - s_px);
uD   = (tD - s_px) / norm(tD - s_px);
nT   = perpTowardOther(s_px, tT, tD);
nD   = perpTowardOther(s_px, tD, tT);
widthEx = double(ALLTAB(ExStim, 7));

%% ---- Uniform grid in screen pixel coords (1..W, 1..H) ----
[gx_im, gy_im] = meshgrid(1:GridStep:W, 1:GridStep:H);
Px = gx_im(:);   % column vector of pixel x positions
Py = gy_im(:);   % column vector of pixel y positions

fprintf('Grid: %d x %d = %d points per stimulus\n', ...
    numel(1:GridStep:W), numel(1:GridStep:H), numel(Px));

%% ---- Accumulate projected positions ----
X_all = [];
Y_all = [];

seenPair = false(nStim, 1);

for stimNum = 1:nStim
    comp    = complementaryStim(stimNum);
    pairKey = min(stimNum, comp);
    if seenPair(pairKey), continue; end
    seenPair(pairKey) = true;

    % Stimulus geometry in pixel coords
    fn_i  = sprintf('stim_%d', stimNum);
    s_i   = toPx(double(ALLCOORDS.(fn_i).s(:))');
    tT_i  = toPx(double(ALLCOORDS.(fn_i).t_fig(:))');
    tD_i  = toPx(double(ALLCOORDS.(fn_i).t_back(:))');

    uT_i  = (tT_i - s_i) / norm(tT_i - s_i);
    uD_i  = (tD_i - s_i) / norm(tD_i - s_i);
    nT_i  = perpTowardOther(s_i, tT_i, tD_i);
    nD_i  = perpTowardOther(s_i, tD_i, tT_i);

    width_i = double(ALLTAB(stimNum, 7));
    halfW_i = width_i / 2;
    lenT_i  = norm(tT_i - s_i);   % target arm length in pixels
    lenD_i  = norm(tD_i - s_i);   % distractor arm length in pixels

    % Displacement of each grid point from the stimulus start point
    dx = Px - s_i(1);
    dy = Py - s_i(2);
    P  = [dx, dy];   % nGrid x 2

    % Project each grid point onto each arm's along/perp axes
    along_T = P * uT_i';   % nGrid x 1
    perp_T  = P * nT_i';

    along_D = P * uD_i';
    perp_D  = P * nD_i';

    % Classify: point is on arm if inside the arm rectangle
    isT = (along_T >= 0) & (along_T <= lenT_i) & (abs(perp_T) <= halfW_i);
    isD = (along_D >= 0) & (along_D <= lenD_i) & (abs(perp_D) <= halfW_i);
    isD(isT) = false;   % target takes priority on overlap

    % Project target-arm points into example frame using GC-normalized coords
    if any(isT)
        aGC = along_T(isT) / width_i;
        pGC = perp_T(isT)  / width_i;
        pEx = s_px + aGC * (uT * widthEx) + pGC * (nT * widthEx);
        X_all = [X_all; pEx(:,1)]; %#ok<AGROW>
        Y_all = [Y_all; pEx(:,2)]; %#ok<AGROW>
    end

    % Project distractor-arm points
    if any(isD)
        aGC = along_D(isD) / width_i;
        pGC = perp_D(isD)  / width_i;
        pEx = s_px + aGC * (uD * widthEx) + pGC * (nD * widthEx);
        X_all = [X_all; pEx(:,1)]; %#ok<AGROW>
        Y_all = [Y_all; pEx(:,2)]; %#ok<AGROW>
    end
end

fprintf('Total projected points (uniform grid, arms only): %d\n', numel(X_all));

%% ---- 2-D density heatmap ----
xEdges = 0:BinSizePx:W;
yEdges = 0:BinSizePx:H;
[dens, ~, ~] = histcounts2(X_all, Y_all, xEdges, yEdges);
dens_sm = imgaussfilt(dens', SmoothSig);
xCtr = (xEdges(1:end-1) + xEdges(2:end)) / 2;
yCtr = (yEdges(1:end-1) + yEdges(2:end)) / 2;

%% ---- Plot ----
figure('Color', 'w', 'Position', [100 100 1024 768]);
img = render_stim_from_ALLCOORDS(ALLCOORDS, ALLTAB, ExStim);
imshow(img, 'InitialMagnification', 'fit');
hold on;
hHeat = imagesc(xCtr, yCtr, dens_sm);
colormap(hot);
alphaData = dens_sm / max(dens_sm(:)) * AlphaMax;
set(hHeat, 'AlphaData', alphaData);
set(gca, 'YDir', 'reverse');
colorbar;
title(sprintf('IT Nilson null projection — UNIFORM %dpx grid (arm classification, no RF data)', GridStep));

%% ---- Save ----
outDir  = fullfile(cfg.repoRoot, 'results', 'rf_maps');
if ~exist(outDir, 'dir'); mkdir(outDir); end
outFile = fullfile(outDir, 'IT_null_projection_uniform_grid_N.png');
exportgraphics(gcf, outFile, 'Resolution', 150);
fprintf('Saved to %s\n', outFile);

%% ===== Local helpers =====
function comp = complementaryStim(i)
block = floor((i-1)/8);
pos   = mod(i-1,8) + 1;
if pos <= 4; comp = block*8 + (pos+4);
else;        comp = block*8 + (pos-4); end
end

function n = perpTowardOther(s_px, t_arm, t_other)
v = t_arm - s_px;
u = v / norm(v);
w = t_other - s_px;
w_perp = w - dot(w,u)*u;
n = w_perp / norm(w_perp);
end
