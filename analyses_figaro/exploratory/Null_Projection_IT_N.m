% Null_Projection_IT_N.m
% Nilson: plots the expected spatial density of IT projected points using the
% exact same projection geometry as the activity movie, but replacing
% every neuron's response with a constant weight of 1.
%
% If the movie clustering matches this null map, the clustering is a
% geometric artifact (RF density × stimulus coverage), not neural selectivity.

repoRoot = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
addpath(repoRoot);
addpath(genpath(fullfile(repoRoot, 'analyses_figaro')));
addpath(genpath(fullfile(repoRoot, 'core')));
addpath(genpath(fullfile(repoRoot, 'utils')));

cfg        = config();
ExStim     = 38;       % example stimulus defining the projection frame
BinSizePx  = 15;      % 2-D histogram bin size in pixels
SmoothSig  = 1.5;     % Gaussian smoothing (bins)
AlphaMax   = 0.75;    % max opacity of the density overlay

%% ---- Load geometry table ----
Sgeo = load(fullfile(cfg.matDir, 'Tall_IT_lines_N.mat'));
Tall_IT   = Sgeo.Tall_IT;
ALLCOORDS = Sgeo.ALLCOORDS;
ALLTAB    = Sgeo.ALLTAB;
nIT = height(Tall_IT(1).T);

%% ---- Example-stimulus frame (mirrors plot_projected_activity_on_example_stim) ----
W = 1024; H = 768;
toPx = @(q) [q(1) + W/2, H/2 - q(2)];

fn   = sprintf('stim_%d', ExStim);
s_px = toPx(double(ALLCOORDS.(fn).s(:))');
tT   = toPx(double(ALLCOORDS.(fn).t_fig(:))');
tD   = toPx(double(ALLCOORDS.(fn).t_back(:))');

uT = (tT - s_px) / norm(tT - s_px);
uD = (tD - s_px) / norm(tD - s_px);
nT = perpTowardOther(s_px, tT, tD);
nD = perpTowardOther(s_px, tD, tT);

widthEx = double(ALLTAB(ExStim, 7));
radEx   = widthEx / 2;

alphaEx     = signedAngle(uD, uT);
sgn         = sign(alphaEx); if sgn == 0, sgn = 1; end
alphaLongEx = alphaEx - sgn * 2 * pi;

%% ---- Accumulate all projected positions ----
X_all = [];
Y_all = [];

nStim    = numel(Tall_IT);
seenPair = false(nStim, 1);
sites    = (1:nIT)';

for stimNum = 1:nStim
    comp    = complementaryStim(stimNum);
    pairKey = min(stimNum, comp);
    if seenPair(pairKey), continue; end
    seenPair(pairKey) = true;

    T      = Tall_IT(stimNum).T(sites, :);
    assign = string(T.assignment);

    x = nan(nIT, 1);
    y = nan(nIT, 1);

    % Target arm
    idxT = (assign == "target") & ~isnan(T.along_GC);
    if any(idxT)
        along = T.along_GC(idxT) * widthEx;
        perp  = T.perp_signed_GC(idxT) * widthEx;
        pT = s_px + along .* uT + perp .* nT;
        x(idxT) = pT(:,1);  y(idxT) = pT(:,2);
    end

    % Distractor arm
    idxD = (assign == "distractor") & ~isnan(T.along_GC);
    if any(idxD)
        along = T.along_GC(idxD) * widthEx;
        perp  = T.perp_signed_GC(idxD) * widthEx;
        pD = s_px + along .* uD + perp .* nD;
        x(idxD) = pD(:,1);  y(idxD) = pD(:,2);
    end

    % Background (arc)
    idxB = (assign == "background") & ~isnan(T.r_s_GC);
    if any(idxB)
        r_px = T.r_s_GC(idxB) * widthEx;
        frac = T.arc_frac_edge(idxB);
        isIn = T.arc_isInner_edge(idxB);

        r_eff = max(r_px, radEx + 1e-6);
        Delta = asin(min(1, radEx ./ r_eff));

        alphaFree     = alphaEx     - sgn*(Delta+Delta);
        alphaLongFree = alphaLongEx + sgn*(Delta+Delta);

        beta = zeros(size(frac));
        beta(isIn)  =  sgn*Delta(isIn)  + frac(isIn)  .* alphaFree(isIn);
        beta(~isIn) = -sgn*Delta(~isIn) + frac(~isIn) .* alphaLongFree(~isIn);

        cb = cos(beta); sb = sin(beta);
        vx = cb*uD(1) - sb*uD(2);
        vy = sb*uD(1) + cb*uD(2);
        pB = s_px + [r_px.*vx, r_px.*vy];
        x(idxB) = pB(:,1);  y(idxB) = pB(:,2);
    end

    valid  = ~isnan(x) & ~isnan(y);
    X_all  = [X_all; x(valid)]; %#ok<AGROW>
    Y_all  = [Y_all; y(valid)]; %#ok<AGROW>
end

fprintf('Total projected points: %d\n', numel(X_all));

%% ---- 2-D density heatmap ----
xEdges = 0 : BinSizePx : W;
yEdges = 0 : BinSizePx : H;
[dens, ~, ~] = histcounts2(X_all, Y_all, xEdges, yEdges);

% Smooth
dens_sm = imgaussfilt(dens', SmoothSig);   % transpose: rows=y, cols=x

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

cb = colorbar;
cb.Label.String = 'Projected point density (count)';
title(sprintf('IT Nilson null projection — geometric density only (stim %d frame)', ExStim));

%% ---- Save ----
outDir = fullfile(cfg.repoRoot, 'results', 'rf_maps');
if ~exist(outDir, 'dir'); mkdir(outDir); end
outFile = fullfile(outDir, 'IT_null_projection_N.png');
exportgraphics(gcf, outFile, 'Resolution', 150);
fprintf('Saved to %s\n', outFile);

%% ===== Local helpers (mirror plot_projected_activity_on_example_stim) =====

function comp = complementaryStim(i)
block = floor((i-1)/8);
pos   = mod(i-1,8) + 1;
if pos <= 4
    comp = block*8 + (pos+4);
else
    comp = block*8 + (pos-4);
end
end

function n = perpTowardOther(s_px, t_arm, t_other)
v = t_arm - s_px;
u = v / norm(v);
w = t_other - s_px;
w_perp = w - dot(w,u)*u;
n = w_perp / norm(w_perp);
end

function ang = signedAngle(a, b)
ang = atan2(a(1)*b(2) - a(2)*b(1), dot(a,b));
end
