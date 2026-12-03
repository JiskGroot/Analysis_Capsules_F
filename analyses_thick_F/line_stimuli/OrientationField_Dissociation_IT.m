function OUT = OrientationField_Dissociation_IT(Puser)
% ORIENTATIONFIELD_DISSOCIATION_IT
% Dissociate object-orientation tuning from attention-field effects in IT.
%
% Two candidate explanations for the observed attention modulation are tested
% against each other per IT site, using the colour-balanced T-D response
% contrast (deltaQuartetLate) as the dependent variable:
%
%   Hypothesis 1 â€“ Object orientation coding:
%     The attention modulation is strongest when the Tâ†’D axis is aligned
%     with the site's preferred attention direction (phi_pref).
%     Predictor: cos_offset = cos(targetDirDeg - phi_pref)  âˆˆ [-1, +1]
%
%   Hypothesis 2 â€“ Attention field / spatial position:
%     The attention modulation is strongest when the object centroid falls
%     further into the preferred-direction hemifield from fixation.
%     Predictor: field_proj = centroid_xy Â· [cos(phi_pref), sin(phi_pref)]
%                (signed distance along preferred axis, in degrees visual angle)
%
% For each site with significant attention-direction tuning, a weighted
% multiple regression is fit:
%   deltaLate ~ beta0 + beta1*cos_offset + beta2*field_proj
%
% Partial RÂ² for each predictor (after controlling for the other) is the
% main summary statistic.
%
% REQUIRES:
%   Attention_TargetSide_Tuning_IT_directiondelta_<monkey>.mat
%   (run Attention_TargetSide_Tuning_IT.m first)
%
% FIGURES:
%   Fig 1 â€“ Orientation alignment effect
%   Fig 2 â€“ Attention field / spatial position effect
%   Fig 3 â€“ Joint variance decomposition

%% Settings
P = struct();
P.Monkey      = 2;       % 1 = Figaro, 2 = Figaro
P.sigAlpha    = 0.05;    % p-value threshold for attention-direction tuning
P.minObs      = 10;      % minimum finite quartets per site for regression
P.nBins       = 6;       % number of bins for population binned plots
P.makeFigures  = true;
P.saveResult   = true;
P.useArrowPref = false;  % if true, use ArrowDirection prefDeg (removes phi_pref circularity)

if nargin >= 1 && ~isempty(Puser)
    fn = fieldnames(Puser);
    for i = 1:numel(fn), P.(fn{i}) = Puser.(fn{i}); end
end

cfg = config_thick_F();

if P.Monkey == 1
    monkeySuffix = 'N';
elseif P.Monkey == 2
    monkeySuffix = 'F';
else
    error('OrientationField_Dissociation_IT:InvalidMonkey', 'P.Monkey must be 1 or 2.');
end

inPath  = fullfile(cfg.matDir, ...
    sprintf('Attention_TargetSide_Tuning_IT_directiondelta_%s.mat', monkeySuffix));
prefTag = '';
if P.useArrowPref, prefTag = '_arrowPref'; end
outPath = fullfile(cfg.matDir, ...
    sprintf('OrientationField_Dissociation_IT_%s%s.mat', monkeySuffix, prefTag));

assert(exist(inPath, 'file') == 2, ...
    'Missing %s.\nRun Attention_TargetSide_Tuning_IT.m first.', inPath);

fprintf('Loading attention-direction data from:\n  %s\n', inPath);
S   = load(inPath, 'OUT');
ATT = S.OUT;

%% Unpack cached attention data
QuartetTable = ATT.QuartetTable;
targetDirDeg = double(QuartetTable.targetDirDeg(:));  % [nQuartets x 1], deg
pairMidX     = double(QuartetTable.pairMidX(:));      % [nQuartets x 1], deg VA
pairMidY     = double(QuartetTable.pairMidY(:));      % [nQuartets x 1], deg VA
nQuartets    = numel(targetDirDeg);

deltaLate    = ATT.deltaQuartetLate;    % [nSites x nQuartets], T-D contrast (spont SD)
varLate      = ATT.varQuartetLate;      % [nSites x nQuartets], variance of above
FitLate      = ATT.FitLate;            % [nSites x 1] struct
isTuned      = ATT.isDirectionTunedLate(:);  % [nSites x 1] logical
nSites       = numel(FitLate);

prefDeg_all  = [FitLate.prefDeg].';
ampAll       = [FitLate.amplitude].';
pValAll      = [FitLate.pValueApprox].';
r2All        = [FitLate.r2TrainPct].';

%% Optionally replace phi_pref with independent estimate from ArrowDirection_Tuning_IT
% This removes the circularity: phi_pref (from overall response) is independent of
% deltaLate (T-D contrast), because mean and difference of the same trials are orthogonal.
if P.useArrowPref
    arrowPath = fullfile(cfg.matDir, ...
        sprintf('ArrowDirection_Tuning_IT_%s.mat', monkeySuffix));
    assert(exist(arrowPath, 'file') == 2, ...
        'Missing %s.\nRun ArrowDirection_Tuning_IT.m first.', arrowPath);
    fprintf('Loading independent phi_pref from:\n  %s\n', arrowPath);
    SA = load(arrowPath, 'OUT');
    arrowPref = [SA.OUT.FitDirectionLate.prefDeg].';
    assert(numel(arrowPref) == nSites, ...
        'ArrowDirection nSites (%d) does not match AttentionTargetSide nSites (%d).', ...
        numel(arrowPref), nSites);
    prefDeg_all = arrowPref;
    fprintf('  Replaced prefDeg with ArrowDirection values (%d finite).\n', ...
        nnz(isfinite(prefDeg_all)));
else
    fprintf('NOTE: phi_pref from AttentionTargetSide (same data as outcome â€” circular for orientation).\n');
end

%% Select all IT sites with a valid direction fit (regardless of significance)
useSite = isfinite(prefDeg_all) & isfinite(ampAll) & (ampAll > 0);
fprintf('Sites selected: %d / %d  (all sites with valid late-window direction fit)\n', ...
    nnz(useSite), nSites);
fprintf('  of which direction-tuned (p<0.05): %d\n', nnz(useSite & isTuned));

siteIdx = find(useSite);
nUse    = numel(siteIdx);

%% Compute the two predictors per site Ã— quartet
% cos_offset(ii, q) = cos(targetDirDeg(q) - prefDeg(ii))
%   +1 = perfectly aligned with preferred direction
%    0 = orthogonal
%   -1 = anti-preferred
%
% field_proj(ii, q) = centroid projected onto preferred direction axis (deg VA)
%   positive = centroid in preferred hemifield
%   negative = centroid in anti-preferred hemifield

cos_offset  = nan(nUse, nQuartets);
field_proj  = nan(nUse, nQuartets);

for ii = 1:nUse
    phi = prefDeg_all(siteIdx(ii));
    cos_offset(ii, :) = cosd(targetDirDeg.' - phi);
    field_proj(ii, :) = pairMidX.' * cosd(phi) + pairMidY.' * sind(phi);
end

deltaLate_use = deltaLate(siteIdx, :);
varLate_use   = varLate(siteIdx, :);

%% Per-site weighted multiple regression
%   deltaLate ~ beta0 + beta1*cos_offset + beta2*field_proj
%   Weights = 1/varLate (inverse-variance weighting)
%
% Partial RÂ² for orientation = (RSS_field_only - RSS_full) / RSS_null
% Partial RÂ² for field       = (RSS_orient_only - RSS_full) / RSS_null

fprintf('Computing per-site weighted regressions (%d sites)...\n', nUse);

beta0         = nan(nUse, 1);
beta1         = nan(nUse, 1);   % orientation coefficient
beta2         = nan(nUse, 1);   % field/position coefficient
partR2_orient = nan(nUse, 1);
partR2_field  = nan(nUse, 1);
totalR2_full  = nan(nUse, 1);
nObs_site     = zeros(nUse, 1);

for ii = 1:nUse
    y  = deltaLate_use(ii, :).';
    v  = varLate_use(ii, :).';
    x1 = cos_offset(ii, :).';
    x2 = field_proj(ii, :).';

    valid = isfinite(y) & isfinite(v) & (v > 0) & isfinite(x1) & isfinite(x2);
    nObs_site(ii) = nnz(valid);
    if nObs_site(ii) < P.minObs, continue; end

    yv  = y(valid);
    vv  = v(valid);
    x1v = x1(valid);
    x2v = x2(valid);

    varFloor = max(median(vv) * 1e-3, 1e-9);
    vv = max(vv, varFloor);
    w  = 1 ./ vv;

    wMu     = sum(w .* yv) / sum(w);
    rss_null = wss_local(yv, w, wMu);
    if rss_null <= 0, continue; end

    % Full model
    X_full  = [ones(nObs_site(ii), 1), x1v, x2v];
    b_full  = wls_local(X_full, yv, w);
    rss_full = wss_local(yv - X_full * b_full, w, 0);

    % Orientation-only model
    X_ori   = [ones(nObs_site(ii), 1), x1v];
    b_ori   = wls_local(X_ori, yv, w);
    rss_ori = wss_local(yv - X_ori * b_ori, w, 0);

    % Field-only model
    X_fld   = [ones(nObs_site(ii), 1), x2v];
    b_fld   = wls_local(X_fld, yv, w);
    rss_fld = wss_local(yv - X_fld * b_fld, w, 0);

    beta0(ii)         = b_full(1);
    beta1(ii)         = b_full(2);
    beta2(ii)         = b_full(3);
    totalR2_full(ii)  = 100 * (1 - rss_full / rss_null);
    partR2_orient(ii) = 100 * max(0, rss_fld  - rss_full) / rss_null;
    partR2_field(ii)  = 100 * max(0, rss_ori  - rss_full) / rss_null;
end

hasReg = isfinite(beta1) & isfinite(beta2);
nReg   = nnz(hasReg);
fprintf('Valid per-site regressions: %d\n', nReg);

% Check correlation between predictors (population-level)
x1_pool = cos_offset(:);
x2_pool = field_proj(:);
valid_pool = isfinite(x1_pool) & isfinite(x2_pool);
r_pred = corr(x1_pool(valid_pool), x2_pool(valid_pool));
fprintf('Correlation between cos_offset and field_proj (population): r = %.3f\n', r_pred);

% Summary statistics
fprintf('\n--- Orientation coefficient (beta1) ---\n');
fprintf('  Median: %.4f  IQR: [%.4f, %.4f]\n', ...
    median(beta1(hasReg)), quantile(beta1(hasReg), 0.25), quantile(beta1(hasReg), 0.75));

fprintf('--- Field coefficient (beta2) ---\n');
fprintf('  Median: %.4f  IQR: [%.4f, %.4f]\n', ...
    median(beta2(hasReg)), quantile(beta2(hasReg), 0.25), quantile(beta2(hasReg), 0.75));

fprintf('--- Partial RÂ² (orientation) ---\n');
fprintf('  Median: %.2f%%  Mean: %.2f%%\n', ...
    median(partR2_orient(hasReg)), mean(partR2_orient(hasReg)));

fprintf('--- Partial RÂ² (field/position) ---\n');
fprintf('  Median: %.2f%%  Mean: %.2f%%\n', ...
    median(partR2_field(hasReg)), mean(partR2_field(hasReg)));

% Sign-rank tests
[p_b1, ~] = signrank(beta1(hasReg));
[p_b2, ~] = signrank(beta2(hasReg));
[p_diff, ~] = signrank(partR2_orient(hasReg) - partR2_field(hasReg));
fprintf('\nSign-rank test beta1 vs 0:          p = %.4g\n', p_b1);
fprintf('Sign-rank test beta2 vs 0:          p = %.4g\n', p_b2);
fprintf('Sign-rank partial RÂ² orient > field: p = %.4g\n', p_diff);

%% Within-site z-scoring for population plots
% Divides each site's response by its SD so all sites contribute equally.
deltaZ = nan(nUse, nQuartets);
for ii = 1:nUse
    y     = deltaLate_use(ii, :);
    valid = isfinite(y);
    if nnz(valid) < P.minObs, continue; end
    mu = mean(y(valid));
    sd = std(y(valid));
    if sd > 0
        deltaZ(ii, :) = (y - mu) / sd;
    end
end

%% Pack output
OUT.P             = P;
OUT.monkeySuffix  = monkeySuffix;
OUT.prefTag       = prefTag;
OUT.nSitesTotal   = nSites;
OUT.nSitesUsed    = nUse;
OUT.siteIdx       = siteIdx;
OUT.prefDeg       = prefDeg_all(siteIdx);
OUT.amplitude     = ampAll(siteIdx);
OUT.r2_ori_fit    = r2All(siteIdx);

OUT.cos_offset    = cos_offset;
OUT.field_proj    = field_proj;
OUT.deltaLate     = deltaLate_use;
OUT.varLate       = varLate_use;
OUT.deltaZ        = deltaZ;

OUT.beta0         = beta0;
OUT.beta1         = beta1;
OUT.beta2         = beta2;
OUT.hasReg        = hasReg;
OUT.partR2_orient = partR2_orient;
OUT.partR2_field  = partR2_field;
OUT.totalR2_full  = totalR2_full;
OUT.nObs_site     = nObs_site;

OUT.p_beta1       = p_b1;
OUT.p_beta2       = p_b2;
OUT.p_partR2diff  = p_diff;
OUT.r_predictors  = r_pred;

if P.saveResult
    save(outPath, 'OUT', '-v7.3');
    fprintf('\nSaved results to:\n  %s\n', outPath);
end

%% Figures
if P.makeFigures
    cOri    = [0.20 0.45 0.80];   % orientation colour (blue)
    cFld    = [0.80 0.33 0.12];   % field colour (orange-red)
    cNeutral = [0.55 0.55 0.55];  % neutral grey

    figDir = cfg.resultsDir;
    make_figure1_orientation(OUT, P, cOri, cNeutral, monkeySuffix, prefTag, figDir);
    make_figure2_field(OUT, QuartetTable, P, cFld, cNeutral, monkeySuffix, prefTag, figDir);
    make_figure3_decomposition(OUT, P, cOri, cFld, monkeySuffix, prefTag, figDir);
end

end  % â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ end main function â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€

% =============================================================================
%  LOCAL FUNCTIONS
% =============================================================================

function b = wls_local(X, y, w)
% Weighted least squares: min_b sum_i w_i*(y_i - X_i*b)^2
Xw = bsxfun(@times, X, sqrt(w));
yw = y .* sqrt(w);
b  = Xw \ yw;
end

function ss = wss_local(r, w, mu)
% Weighted sum of squares about mu
ss = sum(w .* (r - mu).^2);
end

function [bMean, bSEM, bCtr] = bin_by_predictor(xVec, yVec, edges)
% Bin yVec by xVec using given edges, return mean, SEM, centre of each bin.
nBins = numel(edges) - 1;
bMean = nan(1, nBins);
bSEM  = nan(1, nBins);
bCtr  = 0.5 * (edges(1:end-1) + edges(2:end));
for k = 1:nBins
    if k < nBins
        mask = (xVec >= edges(k)) & (xVec < edges(k+1)) & isfinite(yVec);
    else
        mask = (xVec >= edges(k)) & (xVec <= edges(k+1)) & isfinite(yVec);
    end
    vals = yVec(mask);
    if numel(vals) >= 3
        bMean(k) = mean(vals);
        bSEM(k)  = std(vals) / sqrt(numel(vals));
    end
end
end

function s = pval_str(p)
if ~isfinite(p)
    s = 'p = n/a';
elseif p < 0.001
    s = sprintf('p = %.2e', p);
elseif p < 0.05
    s = sprintf('p = %.3f', p);
else
    s = sprintf('p = %.3f (n.s.)', p);
end
end

function save_figure_local(fig, figDir, baseName)
% Save a figure as a full-size PDF.
% Paper dimensions are set to exactly match the figure so no scaling occurs.
if isempty(figDir) || ~exist(figDir, 'dir')
    warning('OrientationField_Dissociation_IT:FigDir', ...
        'Figure directory not found, skipping save: %s', figDir);
    return;
end
outPath = fullfile(figDir, [baseName '.pdf']);

% Read current figure size in inches
set(fig, 'Units', 'inches');
pos = get(fig, 'Position');   % [left bottom width height]
w   = pos(3);
h   = pos(4);

% Set paper to exactly match figure â€” no shrinking, no bestfit
set(fig, 'PaperUnits',    'inches', ...
         'PaperSize',     [w, h],   ...
         'PaperPosition', [0, 0, w, h]);

drawnow;
print(fig, outPath, '-dpdf');
fprintf('Figure saved: %s\n', outPath);
end

function cmap = redblue_local(n)
if nargin < 1, n = 256; end
half = floor(n / 2);
lo   = [linspace(0.15,1,half).', linspace(0.15,1,half).', ones(half,1)];
hi   = [ones(n-half,1), linspace(1,0.15,n-half).', linspace(1,0.15,n-half).'];
cmap = [lo; hi];
end

function draw_schematic_orientation(ax, phi_pref, cOri)
% Draws a schematic illustrating the cos_offset predictor.
hold(ax, 'on');
axis(ax, 'equal'); axis(ax, 'off');

% Unit circle reference
th = linspace(0, 2*pi, 200);
plot(ax, 0.55*cos(th), 0.55*sin(th), '-', 'Color', [0.88 0.88 0.88], 'LineWidth', 1);

% Preferred direction arrow
quiver(ax, 0, 0, 0.50*cosd(phi_pref), 0.50*sind(phi_pref), 0, ...
    'Color', cOri, 'LineWidth', 2.5, 'MaxHeadSize', 0.6);
text(ax, 0.60*cosd(phi_pref), 0.60*sind(phi_pref), '\phi_{pref}', ...
    'Color', cOri, 'FontSize', 10, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');

% Three example stimuli at different orientations relative to phi_pref
offsets = [0, 90, 180];
arm     = 0.32;
colours = {[0.10 0.60 0.15], [0.70 0.65 0.05], [0.72 0.18 0.18]};
labels  = {'cos = +1', 'cos = 0', 'cos = â€“1'};
loff    = [0.08, 0.12, 0.08];   % label radial offset from tip

for k = 1:3
    th_k = phi_pref + offsets(k);
    x1 = arm * cosd(th_k);   y1 = arm * sind(th_k);
    x2 = arm * cosd(th_k+180); y2 = arm * sind(th_k+180);
    plot(ax, [x2 x1], [y2 y1], 'o-', ...
        'Color', colours{k}, 'LineWidth', 2.5, ...
        'MarkerSize', 6, 'MarkerFaceColor', colours{k});
    % Label near target tip (first endpoint)
    text(ax, (arm+loff(k))*cosd(th_k), (arm+loff(k))*sind(th_k), labels{k}, ...
        'Color', colours{k}, 'FontSize', 8.5, 'HorizontalAlignment', 'center');
end

% Fixation
plot(ax, 0, 0, '+k', 'MarkerSize', 9, 'LineWidth', 1.8);

xlim(ax, [-0.90 0.90]); ylim(ax, [-0.90 0.90]);
title(ax, {'Orientation predictor', 'cos(\theta_{T\rightarrowD} â€“ \phi_{pref})'}, ...
    'FontSize', 10, 'FontWeight', 'normal');
end

function draw_schematic_field(ax, phi_pref, cFld)
% Draws a schematic illustrating the field_proj predictor.
hold(ax, 'on');
axis(ax, 'equal'); axis(ax, 'off');

% Preferred direction axis (dashed line through origin)
axLen = 0.65;
plot(ax, [-axLen*cosd(phi_pref) axLen*cosd(phi_pref)], ...
         [-axLen*sind(phi_pref) axLen*sind(phi_pref)], ...
    '--', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.2);

% Preferred direction arrow
quiver(ax, 0, 0, 0.55*cosd(phi_pref), 0.55*sind(phi_pref), 0, ...
    'Color', cFld, 'LineWidth', 2.5, 'MaxHeadSize', 0.6);
text(ax, 0.65*cosd(phi_pref), 0.65*sind(phi_pref), '\phi_{pref}', ...
    'Color', cFld, 'FontSize', 10, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');

% Three centroids at different projections (same orientation, different positions)
projs   = [-0.38, 0.00, 0.38];
perps   = [ 0.15, 0.20, -0.15];   % small perpendicular offsets for clarity
% Red-blue scale: projection from negative (blue) to positive (red)
for k = 1:3
    cx = projs(k)*cosd(phi_pref) + perps(k)*cosd(phi_pref+90);
    cy = projs(k)*sind(phi_pref) + perps(k)*sind(phi_pref+90);
    frac = (projs(k) + 0.40) / 0.80;   % 0..1
    col  = [frac*0.85, 0.20*(1-abs(frac-0.5)*2), (1-frac)*0.85];
    % Draw the stimulus: same orientation for all three
    arm = 0.22;
    th_stim = phi_pref + 30;   % same orientation for all
    plot(ax, cx + arm*cosd([th_stim+180, th_stim]), ...
             cy + arm*sind([th_stim+180, th_stim]), ...
        'o-', 'Color', col, 'LineWidth', 2.5, 'MarkerSize', 6, 'MarkerFaceColor', col);
    % Projection tick
    px = projs(k)*cosd(phi_pref);
    py = projs(k)*sind(phi_pref);
    plot(ax, [cx px], [cy py], ':', 'Color', col*0.7, 'LineWidth', 0.8);
    text(ax, px, py - 0.12, sprintf('%.2fÂ°', projs(k)), ...
        'FontSize', 8, 'HorizontalAlignment', 'center', 'Color', col*0.6);
end

% Fixation
plot(ax, 0, 0, '+k', 'MarkerSize', 9, 'LineWidth', 1.8);
text(ax, 0, -0.10, 'fix', 'FontSize', 7.5, 'HorizontalAlignment', 'center', ...
    'Color', [0.35 0.35 0.35]);

xlim(ax, [-0.90 0.90]); ylim(ax, [-0.90 0.90]);
title(ax, {'Field/position predictor', 'centroid \cdot \phi_{pref}  (pixels from fixation)'}, ...
    'FontSize', 10, 'FontWeight', 'normal');
end

% =============================================================================
%  FIGURE 1 â€“ Orientation alignment effect
% =============================================================================
function make_figure1_orientation(OUT, P, cOri, cNeutral, monkeyStr, prefTag, figDir)

fig = figure('Name', sprintf('Fig1 â€“ Orientation Effect (%s)', monkeyStr), ...
    'Color', 'w', 'Units', 'inches', 'Position', [1 1 16 6]);
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

hasReg   = OUT.hasReg;
prefDeg  = OUT.prefDeg;

% â”€â”€ Panel A: Schematic â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
ax1 = nexttile(tl);
draw_schematic_orientation(ax1, 45, cOri);

% â”€â”€ Panel B: Population binned cosine curve â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
ax2 = nexttile(tl);
hold(ax2, 'on');

x_all = OUT.cos_offset(:);
y_all = OUT.deltaZ(:);
ok    = isfinite(x_all) & isfinite(y_all);
x_use = x_all(ok);
y_use = y_all(ok);

% Fixed edges from -1 to +1
edges_cos = linspace(-1, 1, P.nBins + 1);
[bMean, bSEM, bCtr] = bin_by_predictor(x_use, y_use, edges_cos);

% Background scatter (subsample)
nScat = min(4000, numel(x_use));
ridx  = randperm(numel(x_use), nScat);
plot(ax2, x_use(ridx), y_use(ridx), '.', 'Color', [0.80 0.80 0.80], 'MarkerSize', 4);

% Binned means with error bars
validBin = isfinite(bMean);
errorbar(ax2, bCtr(validBin), bMean(validBin), bSEM(validBin), ...
    'o-', 'Color', cOri, 'LineWidth', 2.2, 'MarkerSize', 8, ...
    'MarkerFaceColor', cOri, 'CapSize', 6);

% Linear regression line through bin means
if sum(validBin) >= 3
    xBC = bCtr(validBin).';
    yBC = bMean(validBin).';
    b   = [ones(numel(xBC),1), xBC] \ yBC;
    xFit = [-1; 1];
    plot(ax2, xFit, b(1) + b(2)*xFit, '--', 'Color', cOri*0.65, 'LineWidth', 1.5);
end

xline(ax2, 0, ':', 'Color', cNeutral, 'LineWidth', 1);
yline(ax2, 0, ':', 'Color', cNeutral, 'LineWidth', 1);
xlabel(ax2, 'cos(\theta_{T\rightarrowD} â€“ \phi_{pref})', 'FontSize', 12);
ylabel(ax2, 'Tâ€“D modulation (within-site z-score)', 'FontSize', 12);
title(ax2, sprintf('Orientation alignment\n(%d sites, %d observations)', ...
    OUT.nSitesUsed, sum(ok)), 'FontSize', 11);

pStr = pval_str(OUT.p_beta1);
nReg = nnz(hasReg);
med1 = median(OUT.beta1(hasReg));
text(ax2, -0.98, max(ylim(ax2))*0.88, ...
    sprintf('\\beta_1 median = %.3f\n%s\n(Wilcoxon, n = %d)', med1, pStr, nReg), ...
    'FontSize', 9, 'VerticalAlignment', 'top');
grid(ax2, 'on'); box(ax2, 'off');
xlim(ax2, [-1.10 1.10]);

% â”€â”€ Panel C: Polar histogram of preferred directions â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
ax3 = nexttile(tl);
ax3Pos = ax3.Position;
delete(ax3);
pax = polaraxes('Parent', fig, 'Position', ax3Pos);

prefPlot  = prefDeg(hasReg);
edgesDeg  = linspace(0, 360, 13);   % 30-degree bins
polarhistogram(pax, deg2rad(prefPlot), deg2rad(edgesDeg), ...
    'FaceColor', cOri, 'EdgeColor', 'w', 'LineWidth', 0.9);
pax.ThetaZeroLocation = 'right';
pax.ThetaDir          = 'counterclockwise';
pax.ThetaTick         = [0 90 180 270];
pax.ThetaTickLabel    = {'R','U','L','D'};
pax.RAxisLocation     = 135;
pax.GridAlpha         = 0.25;
title(pax, sprintf('Preferred attention direction\n(n = %d sites)', numel(prefPlot)), ...
    'FontSize', 11);

sgtitle(fig, ...
    sprintf('Figure 1 â€“ Object Orientation Effect  |  IT, monkey %s  |  late window', monkeyStr), ...
    'FontSize', 13, 'FontWeight', 'bold');
save_figure_local(fig, figDir, sprintf('OrientationField_Fig1_Orientation_%s%s', monkeyStr, prefTag));
end

% =============================================================================
%  FIGURE 2 â€“ Attention field / spatial position effect
% =============================================================================
function make_figure2_field(OUT, QuartetTable, P, cFld, cNeutral, monkeyStr, prefTag, figDir)

fig = figure('Name', sprintf('Fig2 â€“ Field Effect (%s)', monkeyStr), ...
    'Color', 'w', 'Units', 'inches', 'Position', [1 1 16 6]);
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

hasReg = OUT.hasReg;

% â”€â”€ Panel A: Schematic â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
ax1 = nexttile(tl);
draw_schematic_field(ax1, 45, cFld);

% â”€â”€ Panel B: Population binned field plot â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
ax2 = nexttile(tl);
hold(ax2, 'on');

x_all = OUT.field_proj(:);
y_all = OUT.deltaZ(:);
ok    = isfinite(x_all) & isfinite(y_all);
x_use = x_all(ok);
y_use = y_all(ok);

% Quantile-based bin edges to handle asymmetric distributions
edges_fld = quantile(x_use, linspace(0, 1, P.nBins + 1));
edges_fld(end) = edges_fld(end) + 1e-6;  % include maximum
[bMean, bSEM, bCtr] = bin_by_predictor(x_use, y_use, edges_fld);

nScat = min(4000, numel(x_use));
ridx  = randperm(numel(x_use), nScat);
plot(ax2, x_use(ridx), y_use(ridx), '.', 'Color', [0.80 0.80 0.80], 'MarkerSize', 4);

validBin = isfinite(bMean);
errorbar(ax2, bCtr(validBin), bMean(validBin), bSEM(validBin), ...
    'o-', 'Color', cFld, 'LineWidth', 2.2, 'MarkerSize', 8, ...
    'MarkerFaceColor', cFld, 'CapSize', 6);

if sum(validBin) >= 3
    xBC = bCtr(validBin).';
    yBC = bMean(validBin).';
    b2  = [ones(numel(xBC),1), xBC] \ yBC;
    xFit = linspace(min(bCtr(validBin)), max(bCtr(validBin)), 100).';
    plot(ax2, xFit, b2(1) + b2(2)*xFit, '--', 'Color', cFld*0.65, 'LineWidth', 1.5);
end

xline(ax2, 0, ':', 'Color', cNeutral, 'LineWidth', 1);
yline(ax2, 0, ':', 'Color', cNeutral, 'LineWidth', 1);
xlabel(ax2, 'Centroid projection along \phi_{pref} (pixels from fixation)', 'FontSize', 12);
ylabel(ax2, 'Tâ€“D modulation (within-site z-score)', 'FontSize', 12);
title(ax2, sprintf('Centroid position along preferred axis\n(%d observations)', sum(ok)), ...
    'FontSize', 11);

pStr = pval_str(OUT.p_beta2);
med2 = median(OUT.beta2(hasReg));
text(ax2, min(xlim(ax2)) + 0.03*range(xlim(ax2)), max(ylim(ax2))*0.88, ...
    sprintf('\\beta_2 median = %.4f\n%s\n(Wilcoxon, n = %d)', med2, pStr, nnz(hasReg)), ...
    'FontSize', 9, 'VerticalAlignment', 'top');
grid(ax2, 'on'); box(ax2, 'off');

% â”€â”€ Panel C: 2D map in preferred-direction-aligned frame â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
ax3 = nexttile(tl);
hold(ax3, 'on');

pMX = double(QuartetTable.pairMidX(:)).';
pMY = double(QuartetTable.pairMidY(:)).';

xRot_pool = [];
yRot_pool = [];
dZ_pool   = [];

for ii = 1:OUT.nSitesUsed
    phi   = OUT.prefDeg(ii);
    xr    = pMX * cosd(-phi) - pMY * sind(-phi);   % rotate to align phi_pref -> right
    yr    = pMX * sind(-phi) + pMY * cosd(-phi);
    dZ    = OUT.deltaZ(ii, :);
    validQ = isfinite(dZ) & isfinite(xr) & isfinite(yr);
    xRot_pool = [xRot_pool,  xr(validQ)];   %#ok<AGROW>
    yRot_pool = [yRot_pool,  yr(validQ)];   %#ok<AGROW>
    dZ_pool   = [dZ_pool,    dZ(validQ)];   %#ok<AGROW>
end

% Grid and bin
nGrid  = 10;
xEdge  = linspace(prctile(xRot_pool, 2), prctile(xRot_pool, 98), nGrid+1);
yEdge  = linspace(prctile(yRot_pool, 2), prctile(yRot_pool, 98), nGrid+1);
zGrid  = nan(nGrid, nGrid);
nGrid_count = zeros(nGrid, nGrid);

for gx = 1:nGrid
    for gy = 1:nGrid
        if gx < nGrid
            mx = (xRot_pool >= xEdge(gx)) & (xRot_pool < xEdge(gx+1));
        else
            mx = (xRot_pool >= xEdge(gx)) & (xRot_pool <= xEdge(gx+1));
        end
        if gy < nGrid
            my = (yRot_pool >= yEdge(gy)) & (yRot_pool < yEdge(gy+1));
        else
            my = (yRot_pool >= yEdge(gy)) & (yRot_pool <= yEdge(gy+1));
        end
        mask = mx & my;
        nGrid_count(gy, gx) = sum(mask);
        if sum(mask) >= 5
            zGrid(gy, gx) = mean(dZ_pool(mask));
        end
    end
end

xCtr = 0.5 * (xEdge(1:end-1) + xEdge(2:end));
yCtr = 0.5 * (yEdge(1:end-1) + yEdge(2:end));
imagesc(ax3, xCtr, yCtr, zGrid);
axis(ax3, 'xy');

cmap = redblue_local(256);
colormap(ax3, cmap);
zAbs = max(abs(zGrid(isfinite(zGrid))));
if isfinite(zAbs) && zAbs > 0
    caxis(ax3, [-zAbs, zAbs]);
end
cb = colorbar(ax3, 'eastoutside');
cb.Label.String = 'Mean Tâ€“D modulation (z-score)';
cb.Label.FontSize = 9;

% Preferred direction arrow (points right after rotation)
quiver(ax3, mean(xEdge), 0, range(xEdge)*0.28, 0, 0, ...
    'w', 'LineWidth', 2.5, 'MaxHeadSize', 0.6);
plot(ax3, mean(xEdge([1 end])), mean(yEdge([1 end])), '+w', ...
    'MarkerSize', 8, 'LineWidth', 2);

xlabel(ax3, 'Along \phi_{pref} (pixels from fixation)', 'FontSize', 12);
ylabel(ax3, 'Perpendicular to \phi_{pref} (pixels)', 'FontSize', 12);
title(ax3, {'Mean Tâ€“D modulation by centroid position', '(preferred direction aligned to right)'}, ...
    'FontSize', 10);

sgtitle(fig, ...
    sprintf('Figure 2 â€“ Attention Field Effect  |  IT, monkey %s  |  late window', monkeyStr), ...
    'FontSize', 13, 'FontWeight', 'bold');
save_figure_local(fig, figDir, sprintf('OrientationField_Fig2_Field_%s%s', monkeyStr, prefTag));
end

% =============================================================================
%  FIGURE 3 â€“ Joint variance decomposition
% =============================================================================
function make_figure3_decomposition(OUT, P, cOri, cFld, monkeyStr, prefTag, figDir)

fig = figure('Name', sprintf('Fig3 â€“ Joint Decomposition (%s)', monkeyStr), ...
    'Color', 'w', 'Units', 'inches', 'Position', [1 1 16 6]);
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

hasReg    = OUT.hasReg;
pR2_ori   = OUT.partR2_orient(hasReg);
pR2_fld   = OUT.partR2_field(hasReg);
nR        = numel(pR2_ori);
oriDom    = pR2_ori >= pR2_fld;

% â”€â”€ Panel A: Bar chart of mean partial RÂ² â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
ax1 = nexttile(tl);
hold(ax1, 'on');

means  = [mean(pR2_ori), mean(pR2_fld)];
sems   = [std(pR2_ori)/sqrt(nR), std(pR2_fld)/sqrt(nR)];

hBar = bar(ax1, 1:2, means, 0.55, 'FaceColor', 'flat');
hBar.CData(1,:) = cOri;
hBar.CData(2,:) = cFld;
errorbar(ax1, 1:2, means, sems, 'k.', 'LineWidth', 1.8, 'CapSize', 9);

ax1.XTick      = [1 2];
ax1.XTickLabel = {'Orientation', 'Field/position'};
ylabel(ax1, 'Mean partial RÂ² (%)', 'FontSize', 12);
title(ax1, 'Unique variance explained', 'FontSize', 11);

ylimTop = max(means + sems) * 1.55;
if ~isfinite(ylimTop) || ylimTop <= 0, ylimTop = 5; end
ylim(ax1, [0, ylimTop]);

pStr_diff = pval_str(OUT.p_partR2diff);
text(ax1, 1.5, ylimTop * 0.93, pStr_diff, 'FontSize', 9.5, ...
    'HorizontalAlignment', 'center', 'Color', [0.30 0.30 0.30]);
grid(ax1, 'on'); box(ax1, 'off');

% â”€â”€ Panel B: Scatter partial RÂ² orientation vs field â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
ax2 = nexttile(tl);
hold(ax2, 'on');

scatter(ax2, pR2_ori(oriDom),  pR2_fld(oriDom),  45, cOri, 'filled', ...
    'MarkerFaceAlpha', 0.70, 'DisplayName', 'Orientation-dominant');
scatter(ax2, pR2_ori(~oriDom), pR2_fld(~oriDom), 45, cFld, 'filled', ...
    'MarkerFaceAlpha', 0.70, 'DisplayName', 'Field-dominant');

maxVal = max([pR2_ori; pR2_fld; 1]);
plot(ax2, [0 maxVal], [0 maxVal], 'k--', 'LineWidth', 1.3);

xlabel(ax2, 'Partial RÂ² â€“ Orientation (%)', 'FontSize', 12);
ylabel(ax2, 'Partial RÂ² â€“ Field/position (%)', 'FontSize', 12);
title(ax2, sprintf('Per-site partial RÂ²\nn = %d sites', nR), 'FontSize', 11);

text(ax2, maxVal*0.04, maxVal*0.94, ...
    sprintf('%d (%.0f%%) orientation-dominant', nnz(oriDom),  100*nnz(oriDom)/nR), ...
    'Color', cOri, 'FontSize', 9.5);
text(ax2, maxVal*0.04, maxVal*0.84, ...
    sprintf('%d (%.0f%%) field-dominant',        nnz(~oriDom), 100*nnz(~oriDom)/nR), ...
    'Color', cFld, 'FontSize', 9.5);

xlim(ax2, [0 maxVal]); ylim(ax2, [0 maxVal]);
grid(ax2, 'on'); box(ax2, 'off'); axis(ax2, 'square');
legend(ax2, 'show', 'Location', 'northeast', 'FontSize', 8.5);

% â”€â”€ Panel C: Paired comparison (connected dots + box overlay) â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
ax3 = nexttile(tl);
hold(ax3, 'on');

% Individual paired lines (transparent)
for ii = 1:nR
    lineCol = oriDom(ii)*cOri + (~oriDom(ii))*cFld;
    plot(ax3, [1 2], [pR2_ori(ii), pR2_fld(ii)], '-', ...
        'Color', [lineCol, 0.12], 'LineWidth', 0.9);
end

% Box plots (lightweight, no Toolbox required)
draw_box_local(ax3, 1, pR2_ori, cOri);
draw_box_local(ax3, 2, pR2_fld, cFld);

% Group means with error bars on top
plot(ax3, [1 2], [mean(pR2_ori), mean(pR2_fld)], 'ko-', ...
    'LineWidth', 2.2, 'MarkerSize', 9, 'MarkerFaceColor', 'k');
errorbar(ax3, 1, mean(pR2_ori), std(pR2_ori)/sqrt(nR), 'k', ...
    'LineWidth', 2, 'CapSize', 8);
errorbar(ax3, 2, mean(pR2_fld), std(pR2_fld)/sqrt(nR), 'k', ...
    'LineWidth', 2, 'CapSize', 8);

ax3.XTick      = [1 2];
ax3.XTickLabel = {'Orientation', 'Field/position'};
ylabel(ax3, 'Partial RÂ² (%)', 'FontSize', 12);
pStr_diff = pval_str(OUT.p_partR2diff);
title(ax3, sprintf('Paired comparison\n(Wilcoxon: %s)', pStr_diff), 'FontSize', 11);
xlim(ax3, [0.4 2.6]);
grid(ax3, 'on'); box(ax3, 'off');

sgtitle(fig, ...
    sprintf('Figure 3 â€“ Joint Variance Decomposition  |  IT, monkey %s  |  late window', monkeyStr), ...
    'FontSize', 13, 'FontWeight', 'bold');
save_figure_local(fig, figDir, sprintf('OrientationField_Fig3_Decomposition_%s%s', monkeyStr, prefTag));
end

function draw_box_local(ax, xPos, vals, col)
% Minimal box plot: IQR box + median + whiskers (no Statistics Toolbox required).
vals = vals(isfinite(vals));
if numel(vals) < 4, return; end
q    = quantile(vals, [0.25 0.50 0.75]);
iqrV = q(3) - q(1);
lo   = max(min(vals), q(1) - 1.5*iqrV);
hi   = min(max(vals), q(3) + 1.5*iqrV);
bw   = 0.20;
patch(ax, xPos + [-bw bw bw -bw -bw], [q(1) q(1) q(3) q(3) q(1)], ...
    col, 'FaceAlpha', 0.25, 'EdgeColor', col, 'LineWidth', 1.5);
plot(ax, xPos + [-bw bw], [q(2) q(2)], '-', 'Color', col, 'LineWidth', 2.8);
plot(ax, [xPos xPos], [lo q(1)], '-', 'Color', col, 'LineWidth', 1.5);
plot(ax, [xPos xPos], [q(3) hi],  '-', 'Color', col, 'LineWidth', 1.5);
end
