%% fig4a_within.m
% Fig. 4a, within-site version using all arrays. Each site is compared only
% with itself, and only within one object configuration (class x rotation):
%
%   m(site, cfg, pos) = a(site, cfg) + b(pos) + e
%
% m = attended - distractor modulation (baseline-corrected, WIN), a = one
% offset per site and configuration, b = position profile. The offsets absorb
% everything that differs between sites (array, RF location, overall
% modulation) and between configurations, so b is estimated only from
% differences between positions shown to the same site in the same
% configuration. Positions a configuration did not include simply drop out.
% Only differences between positions are identified: b is shown relative to
% its mean over the 9 positions. Fitted by demeaning within (site, cfg)
% groups (Frisch-Waugh); minimum-norm solution, which gives sum(b) = 0.
%
% Uncertainty: bootstrap over sites (sites within an array share RF location
% and stimuli, so this is optimistic) and leave-one-array-out.
% Shown next to the strictly matched profile (fig4a_matched.m, centred the
% same way) and the current pooled profile (fig4a_clean.m).
%
% Inputs (workspace, optional): MONKEY, SNR_TH, WIN, NBOOT, OUT_DIR
% Needs: raw normMUA (first run ~10 min, then cached), fig4a_matched_<M>.mat,
% fig4a_clean_<M>.mat

if ~exist('MONKEY', 'var'),  MONKEY = 'N'; end
if ~exist('SNR_TH', 'var'),  SNR_TH = 2; end
if ~exist('WIN', 'var'),     WIN = [200 500]; end
if ~exist('NBOOT', 'var'),   NBOOT = 5000; end
if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
DATA_ROOT = '\\vs03\vs03-vandc-2\Object_attention\Shapes\';
CODE_DIR = [DATA_ROOT '_code\'];
BIN_MS = 10;
nPos = 9;
COL_ATT = [46 184 84] / 255;
COL_DIS = [140 71 184] / 255;
REF = [200 200 200] / 255;
POS_NAMES = {'Background', 'Border', 'Centre', 'Border', 'Gap', 'Border', 'Centre', 'Border', 'Background'};

if MONKEY == 'N', task = 'Shapes_nat_9pos4'; else, task = 'nat_9pos4'; end
base = [DATA_ROOT 'monkey' MONKEY '\ObjAtt_' task];
cacheFile = fullfile(OUT_DIR, sprintf('fig4a_within_cache_%s.mat', MONKEY));

%% per site x configuration x position x fg traces (10-ms bins), cached
if isfile(cacheFile)
    load(cacheFile);
else
    m_trials = matfile([base '_MUA_trials.mat']);
    ALLMAT = m_trials.ALLMAT;              % [trial array cones fg class angle cc pos correct day]
    m_norm = matfile([base '_normMUA.mat']);
    SNR_all = min(m_norm.SNR, [], 2);
    sz = size(m_norm, 'normMUA');
    tb = m_trials.tb; tb = double(tb(1:sz(3)));
    nB = floor(numel(tb) / BIN_MS);
    tbin = mean(reshape(tb(1:nB * BIN_MS), BIN_MS, nB), 1);
    ok = ALLMAT(:, 9) == 1 & ALLMAT(:, 2) <= 8;
    key = round(ALLMAT(:, [5 6]) * 100) / 100;
    arrays = unique(ALLMAT(ok, 2))';
    S = struct('array', {}, 'cfg', {}, 'X', {}, 'nTr', {}, 'snr', {}, 'chans', {});
    for a = arrays
        isA = ok & ALLMAT(:, 2) == a;
        cfg = unique(key(isA, :), 'rows');
        chans = (64 * (a - 1) + 1):(64 * a);
        tic
        X = m_norm.normMUA(chans(1):chans(end), :, :);
        Xb = nan(64, size(cfg, 1), nPos, 2, nB, 'single');
        nTr = zeros(size(cfg, 1), nPos, 2);
        for c = 1:size(cfg, 1)
            for p = 1:nPos
                for fg = 1:2
                    f = isA & key(:, 1) == cfg(c, 1) & key(:, 2) == cfg(c, 2) & ALLMAT(:, 8) == p & ALLMAT(:, 4) == fg;
                    nTr(c, p, fg) = sum(f);
                    if any(f)
                        tr = squeeze(mean(X(:, f, 1:nB * BIN_MS), 2, 'omitnan'));      % 64 x t
                        Xb(:, c, p, fg, :) = reshape(mean(reshape(tr, 64, BIN_MS, nB), 2), 64, 1, 1, 1, nB);
                    end
                end
            end
        end
        S(end + 1) = struct('array', a, 'cfg', cfg, 'X', Xb, 'nTr', nTr, 'snr', SNR_all(chans), 'chans', chans); %#ok<SAGROW>
        fprintf('  array %d: %d configurations, read+avg %.0f s\n', a, size(cfg, 1), toc);
        clear X
    end
    save(cacheFile, 'S', 'tbin', '-v7.3');
end

%% observations: one per (site, cfg, pos) with trials in both conditions
inW = tbin >= WIN(1) & tbin <= WIN(2);
base_ = tbin < 0;
obsY = []; obsYt = []; obsPos = []; obsGrp = []; obsSite = []; obsArr = [];
g = 0; site = 0;
for k = 1:numel(S)
    has = all(S(k).nTr > 0, 3);                            % cfg x pos
    for ch = find(S(k).snr >= SNR_TH)'
        site = site + 1;
        for c = 1:size(S(k).cfg, 1)
            pp = find(has(c, :));
            if isempty(pp), continue; end
            g = g + 1;
            for p = pp
                m = squeeze(double(S(k).X(ch, c, p, 2, :) - S(k).X(ch, c, p, 1, :)))';
                m = m - mean(m(base_));
                obsY(end + 1, 1) = mean(m(inW)); %#ok<SAGROW>
                obsYt(end + 1, :) = m; %#ok<SAGROW>
                obsPos(end + 1, 1) = p; obsGrp(end + 1, 1) = g; %#ok<SAGROW>
                obsSite(end + 1, 1) = site; obsArr(end + 1, 1) = S(k).array; %#ok<SAGROW>
            end
        end
    end
end
nSite = max(obsSite);
siteArr = accumarray(obsSite, obsArr, [], @max);

% within-group demeaning (Frisch-Waugh) and per-site normal equations
Dm = full(sparse((1:numel(obsPos))', obsPos, 1, numel(obsPos), nPos));
Dm = Dm - grpMean(Dm, obsGrp);
Yd = obsY - grpMean(obsY, obsGrp);
Ydt = obsYt - grpMean(obsYt, obsGrp);
XtX = zeros(nPos, nPos, nSite); XtY = zeros(nPos, nSite);
for s = 1:nSite
    r = obsSite == s;
    XtX(:, :, s) = Dm(r, :)' * Dm(r, :);
    XtY(:, s) = Dm(r, :)' * Yd(r);
end
solve = @(idx) pinv(sum(XtX(:, :, idx), 3)) * sum(XtY(:, idx), 2);
bW = solve(1:nSite);
bWt = pinv(Dm' * Dm) * (Dm' * Ydt);                         % pos x time bins

rng(1);
bootB = zeros(nPos, NBOOT);
for i = 1:NBOOT
    bootB(:, i) = solve(randi(nSite, nSite, 1));
end
ciW = prctile(bootB, [2.5 97.5], 2);
ua = unique(siteArr)';
looB = zeros(nPos, numel(ua));
for k = 1:numel(ua)
    looB(:, k) = solve(find(siteArr ~= ua(k)));
end

% absolute level: each (site, cfg) offset is that site's predicted mean over
% all 9 positions (a = mean(y) - mean(b at the tested positions)); averaging
% the offsets per site and then over sites, and adding it to b, gives the
% modulation the average site would show at each position had it been tested
% at all 9 (valid under the additive model)
[~, ~, gi] = unique(obsGrp);
gY = accumarray(gi, obsY, [], @mean);
gYt = cell2mat(arrayfun(@(j) accumarray(gi, obsYt(:, j), [], @mean), 1:size(obsYt, 2), 'UniformOutput', false));
gW = cell2mat(arrayfun(@(p) accumarray(gi, obsPos == p, [], @mean), 1:nPos, 'UniformOutput', false));
gSite = accumarray(gi, obsSite, [], @max);
sY = accumarray(gSite, gY, [], @mean);
sYt = cell2mat(arrayfun(@(j) accumarray(gSite, gYt(:, j), [], @mean), 1:size(gYt, 2), 'UniformOutput', false));
sW = cell2mat(arrayfun(@(p) accumarray(gSite, gW(:, p), [], @mean), 1:nPos, 'UniformOutput', false));
absOf = @(idx, b) b + mean(sY(idx) - sW(idx, :) * b);
aW = absOf((1:nSite)', bW);
aWt = bWt + mean(sYt - sW * bWt, 1);                     % pos x time bins
bootA = zeros(nPos, NBOOT);
rng(2);
for i = 1:NBOOT
    idx = randi(nSite, nSite, 1);
    bootA(:, i) = absOf(idx, solve(idx));
end
ciA = prctile(bootA, [2.5 97.5], 2);
sdA = std(bootA, 0, 2);                                   % for p beyond the bootstrap resolution
pA = 2 * min(mean(bootA > 0, 2), mean(bootA < 0, 2));
looA = cell2mat(arrayfun(@(k) absOf(find(siteArr ~= ua(k)), looB(:, k)), 1:numel(ua), 'UniformOutput', false));

% contrasts (differences between positions, so independent of the centring)
CON = {'Attended vs distractor object (2-4 vs 6-8)', [0 1 1 1 0 -1 -1 -1 0] / 3;
       'Attended: border vs centre (2,4 vs 3)',      [0 .5 -1 .5 0 0 0 0 0];
       'Distractor: border vs centre (6,8 vs 7)',    [0 0 0 0 0 .5 -1 .5 0];
       'Inner borders (4 vs 6)',                     [0 0 0 1 0 -1 0 0 0];
       'Backgrounds (1 vs 9)',                       [1 0 0 0 0 0 0 0 -1]};
nC = size(CON, 1);
Cm = cell2mat(CON(:, 2));
conW = Cm * bW; conWboot = Cm * bootB; conWloo = Cm * looB;
pW = 2 * min(mean(conWboot > 0, 2), mean(conWboot < 0, 2));

% matched (fig4a_matched.m) and pooled (fig4a_clean.m) profiles, same contrasts
Mt = load(fullfile(OUT_DIR, sprintf('fig4a_matched_%s.mat', MONKEY)));
Cl = load(fullfile(OUT_DIR, sprintf('fig4a_clean_%s.mat', MONKEY)));
bM = Mt.muM(:) - mean(Mt.muM);
nM = size(Mt.siteM, 1);
bootM = zeros(nPos, NBOOT);
for i = 1:NBOOT
    x = mean(Mt.siteM(randi(nM, nM, 1), :), 1)';
    bootM(:, i) = x - mean(x);
end
ciM = prctile(bootM, [2.5 97.5], 2);
conM = Cm * bM; conMboot = Cm * bootM;
pM = 2 * min(mean(conMboot > 0, 2), mean(conMboot < 0, 2));
bP = Cl.mu(:) - mean(Cl.mu);

fprintf('\nFig. 4a within-site  monkey %s  SNR>=%g  window %d-%d ms\n', MONKEY, SNR_TH, WIN);
fprintf('  %d sites (arrays %s), %d site x configuration groups, %d observations\n', nSite, mat2str(ua), ...
    max(obsGrp), numel(obsY));
fprintf('  sites per position: %s\n', mat2str(arrayfun(@(p) numel(unique(obsSite(obsPos == p))), 1:nPos)));
fprintf('  pos | within-site [95%% CI]        | matched (centred) | pooled (centred)\n');
for p = 1:nPos
    fprintf('  %3d | %+.3f [%+.3f %+.3f]   | %+.3f            | %+.3f\n', p, bW(p), ciW(p, :), bM(p), bP(p));
end
fprintf('  contrast                                     | within-site [95%% CI] p   | leave-one-array-out   | matched [95%% CI] p\n');
ciCW = prctile(conWboot, [2.5 97.5], 2); ciCM = prctile(conMboot, [2.5 97.5], 2);
for i = 1:nC
    fprintf('  %-44s | %+.3f [%+.3f %+.3f] %.3g | %+.3f to %+.3f | %+.3f [%+.3f %+.3f] %.3g\n', CON{i, 1}, ...
        conW(i), ciCW(i, :), pW(i), min(conWloo(i, :)), max(conWloo(i, :)), conM(i), ciCM(i, :), pM(i));
end

%% figure
cm = load([CODE_DIR 'cmap_3d.mat']);
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 17.5 7.6], ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', 6, ...
    'DefaultTextFontSize', 6, 'DefaultAxesLineWidth', 0.5, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
yl = 0.5 + [0 nPos];

% profiles
ax1 = axes(fig, 'Units', 'centimeters', 'Position', [2.0 1.5 3.4 4.8]);
hold(ax1, 'on');
xl = 0.16;
patch(ax1, [-xl xl xl -xl], [1.5 1.5 4.5 4.5], COL_ATT, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
patch(ax1, [-xl xl xl -xl], [5.5 5.5 8.5 8.5], COL_DIS, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
xline(ax1, 0, 'Color', REF);
hP = plot(ax1, bP, 1:nPos, '-', 'Color', [.65 .65 .65], 'LineWidth', 0.75);
off = 0.13;
for p = 1:nPos
    plot(ax1, ciM(p, :), [p p] + off, 'Color', [.45 .45 .45], 'LineWidth', 0.75);
    plot(ax1, ciW(p, :), [p p] - off, 'k', 'LineWidth', 1);
end
hM = plot(ax1, bM, (1:nPos) + off, '--o', 'Color', [.45 .45 .45], 'MarkerSize', 2.5, ...
    'MarkerFaceColor', 'w', 'LineWidth', 0.75);
hW = plot(ax1, bW, (1:nPos) - off, '-o', 'Color', 'k', 'MarkerSize', 3, 'MarkerFaceColor', 'k', 'LineWidth', 1);
set(ax1, 'YDir', 'reverse', 'YLim', yl, 'XLim', [-xl xl], 'YTick', 1:nPos, 'YTickLabel', ...
    compose('%d %s', (1:nPos)', string(POS_NAMES')), 'XTick', [-0.1 0 0.1]);
xlabel(ax1, sprintf('Modulation relative to\nmean over positions'));
legend(ax1, [hW hM hP], {sprintf('Within-site, all arrays (n = %d)', nSite), ...
    sprintf('Strictly matched (n = %d)', nM), 'Pooled (current panel a)'}, 'Box', 'off', 'FontSize', 5, ...
    'Units', 'centimeters', 'Position', [1.9 6.5 3.4 0.9]);

% within-site time course
ax2 = axes(fig, 'Units', 'centimeters', 'Position', [6.7 1.5 4.2 4.8]);
tK = tbin >= -100 & tbin <= 500;
imagesc(ax2, tbin(tK), 1:nPos, smoothdata(bWt(:, tK), 2, 'gaussian', 4));
colormap(ax2, cm.cmap_3d); clim(ax2, [-0.08 0.08]); hold(ax2, 'on');
xline(ax2, 0, ':', 'Color', [.3 .3 .3]);
for yb = [1.5 4.5 5.5 8.5], yline(ax2, yb, 'Color', 'w', 'LineWidth', 0.75); end
set(ax2, 'YDir', 'reverse', 'YTick', 1:nPos, 'XTick', 0:200:400, 'TickLength', [0.015 0.015]);
xlabel(ax2, 'Time (ms)');
title(ax2, 'Within-site profile over time', 'FontWeight', 'normal', 'FontSize', 6);
cb = colorbar(ax2, 'southoutside'); cb.Units = 'centimeters';
cb.Position = [7.8 0.35 3.1 0.12]; cb.Ticks = [-0.05 0 0.05]; cb.TickDirection = 'out';
ax2.Position = [6.7 1.5 4.2 4.8];

% contrasts
ax3 = axes(fig, 'Units', 'centimeters', 'Position', [14.2 1.5 3.0 4.8]);
hold(ax3, 'on');
xline(ax3, 0, 'Color', REF);
for i = 1:nC
    plot(ax3, ciCM(i, :), [i i] + off, 'Color', [.45 .45 .45], 'LineWidth', 0.75);
    plot(ax3, conM(i), i + off, 'o', 'Color', [.45 .45 .45], 'MarkerFaceColor', 'w', 'MarkerSize', 2.5);
    plot(ax3, [min(conWloo(i, :)) max(conWloo(i, :))], [i i] - off, 'Color', [0.85 0.45 0.1], 'LineWidth', 2.5);
    plot(ax3, ciCW(i, :), [i i] - off, 'k', 'LineWidth', 1);
    plot(ax3, conW(i), i - off, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 3);
    s = stars(pW(i));
    if ~isempty(s), text(ax3, ciCW(i, 2) + 0.008, i - off, s, 'VerticalAlignment', 'middle'); end
end
mn = char(8722);
lbl = {['Attended ' mn ' distractor'], ['Att.: border ' mn ' centre'], ['Dist.: border ' mn ' centre'], ...
    ['Border 4 ' mn ' border 6'], ['Background 1 ' mn ' 9']};
set(ax3, 'YDir', 'reverse', 'YLim', [0.4 nC + 0.6], 'YTick', 1:nC, 'YTickLabel', lbl, 'XLim', [-0.1 0.3], ...
    'XTick', [-0.1 0 0.1 0.2 0.3], 'TickLabelInterpreter', 'none');
xlabel(ax3, 'Difference in modulation');
text(ax3, -0.1, -0.2, sprintf('black: within-site (95%% CI, site bootstrap)\norange: range leaving one array out\ngrey: strictly matched'), ...
    'FontSize', 5, 'VerticalAlignment', 'bottom');
set(fig, 'Renderer', 'painters');

tag = sprintf('fig4a_within_%s', MONKEY);
exportgraphics(fig, fullfile(OUT_DIR, [tag '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(OUT_DIR, [tag '.png']), 'Resolution', 300);
save(fullfile(OUT_DIR, [tag '.mat']), 'bW', 'ciW', 'bWt', 'tbin', 'looB', 'conW', 'ciCW', 'pW', 'conWloo', ...
    'bM', 'ciM', 'conM', 'ciCM', 'pM', 'bP', 'CON', 'nSite', 'siteArr', 'WIN', 'SNR_TH', ...
    'aW', 'aWt', 'ciA', 'pA', 'sdA', 'looA');
fprintf('  saved %s.{pdf,png,mat}\n', fullfile(OUT_DIR, tag));

%% absolute profile and 3D surfaces: pooled (current panel a) vs within-site
fprintf('\n  absolute within-site profile (offsets put back)\n');
fprintf('  pos | within-site [95%% CI]  p      | leave-one-array-out | pooled\n');
for p = 1:nPos
    fprintf('  %3d | %+.3f [%+.3f %+.3f] %6.3g | %+.3f to %+.3f    | %+.3f\n', p, aW(p), ciA(p, :), pA(p), ...
        min(looA(p, :)), max(looA(p, :)), Cl.mu(p));
end
nBin = numel(tbin);
pooledT = squeeze(mean(reshape(Cl.modMap(:, 1:nBin * BIN_MS), nPos, BIN_MS, nBin), 2));   % 40-ms smoothed, binned
surfs = {smoothdata(pooledT, 2, 'gaussian', 6), sprintf('Pooled (current panel a), n = %d-%d per position', ...
             min(Cl.nChan), max(Cl.nChan));
         smoothdata(aWt, 2, 'gaussian', 7), sprintf('Within-site, all %d sites', nSite)};
fig2 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 17 7.5], ...
    'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', 6, ...
    'DefaultTextFontSize', 6, 'DefaultAxesLineWidth', 0.5, 'DefaultAxesTickDir', 'out');
tK = tbin >= -100 & tbin <= 495;
yF = 1:0.2:nPos;
for k = 1:2
    M = surfs{k, 1}(:, tK);
    Z = interp1(1:nPos, M, yF, 'pchip');
    ax = axes(fig2, 'Units', 'centimeters', 'Position', [1.2 + 8.4 * (k - 1), 0.6, 7.2, 6.0]);
    surf(ax, tbin(tK), yF, Z, 'EdgeColor', 'none', 'FaceColor', 'interp');
    colormap(ax, cm.cmap_3d); clim(ax, [-0.12 0.12]); hold(ax, 'on');
    for p = 1:nPos
        plot3(ax, tbin(tK), p * ones(1, sum(tK)), M(p, :), 'Color', [.15 .15 .15], 'LineWidth', 0.3);
    end
    [~, i0] = min(abs(tbin(tK)));
    plot3(ax, zeros(size(yF)), yF, Z(:, i0)', ':', 'Color', [.3 .3 .3], 'LineWidth', 0.5);
    axis(ax, [-100 500 0.8 nPos + 0.2 -0.25 0.2]);
    view(ax, [-61 42]);
    set(ax, 'YDir', 'reverse', 'XTick', 0:200:400, 'YTick', 1:nPos, 'ZTick', [-0.2 0 0.2], ...
        'Color', 'none', 'TickLength', [0.02 0.02], 'Box', 'off');
    grid(ax, 'off');
    xlabel(ax, 'Time (ms)'); ylabel(ax, 'RF position'); zlabel(ax, 'Modulation');
    title(ax, surfs{k, 2}, 'FontWeight', 'normal', 'FontSize', 7);
end
set(fig2, 'Renderer', 'painters');
tag2 = sprintf('fig4a_within_surface_%s', MONKEY);
exportgraphics(fig2, fullfile(OUT_DIR, [tag2 '.png']), 'Resolution', 300);
exportgraphics(fig2, fullfile(OUT_DIR, [tag2 '.pdf']), 'ContentType', 'vector');
fprintf('  saved %s.{pdf,png}\n', fullfile(OUT_DIR, tag2));

function M = grpMean(X, g)
[~, ~, gi] = unique(g);
S = zeros(max(gi), size(X, 2));
for j = 1:size(X, 2), S(:, j) = accumarray(gi, X(:, j), [], @mean); end
M = S(gi, :);
end

function s = stars(p)
s = '';
if p < 0.05, s = '*'; end
if p < 0.01, s = '**'; end
if p < 0.001, s = '***'; end
end
