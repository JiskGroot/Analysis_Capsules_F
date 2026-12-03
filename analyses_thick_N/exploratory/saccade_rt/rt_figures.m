% rt_figures.m
% Figure for rt_compute.m results. Set DATASET = 'lines' / 'thick2'.
% Output: results_thick/saccade_rt/rt_fig_<DATASET>.pdf/.png

if ~exist('DATASET', 'var'), DATASET = 'lines'; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', '..'));
cfgT = config_thick();
outDir = fullfile(cfgT.resultsDir, 'saccade_rt');
R = load(fullfile(outDir, sprintf('rt_results_%s.mat', DATASET)));

% colours: anticipatory = orange; Q1 (fast) -> Q4 (slow) = one-hue blue ramp; pooled = grey
cAnt = hex2rgb('#eb6834');
cQ   = [hex2rgb('#86b6ef'); hex2rgb('#3987e5'); hex2rgb('#256abf'); hex2rgb('#104281')];
cNon = hex2rgb('#8a8984');
cols = [cAnt; cQ; cNon];
ink  = hex2rgb('#52514e');  grid = [0.85 0.85 0.85];

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 34 26], 'Visible', 'off');
tl = tiledlayout(fig, 4, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('Nilson %s: attentional modulation (T-D) by saccadic RT', DATASET), 'FontSize', 11);

%% Behaviour
b = R.beh;  rtA = b.rtAll;  c = b.correct;
ax = nexttile(tl, 1, [1 2]);  hold(ax, 'on');
edges = 0:10:500;
histogram(ax, rtA(c), edges, 'FaceColor', [0.55 0.55 0.55], 'EdgeColor', 'w', 'DisplayName', 'correct');
histogram(ax, rtA(~c), edges, 'FaceColor', cAnt * 0.6 + 0.4, 'EdgeColor', 'w', 'DisplayName', 'error');
xline(ax, R.ANT_MS, '--', 'Color', ink, 'HandleVisibility', 'off');
text(ax, R.ANT_MS - 5, ax.YLim(2) * 0.95, 'anticipatory', 'HorizontalAlignment', 'right', 'Color', ink, 'FontSize', 7);
xlabel(ax, 'RT re go cue (ms)');  ylabel(ax, 'trials');  legend(ax, 'Box', 'off', 'Location', 'northeast');
style(ax, grid);

ax = nexttile(tl, 3, [1 1]);  hold(ax, 'on');
isA = rtA < R.ANT_MS;  nonRT = rtA(~isA);  q = discretize(nonRT, [-inf prctile(nonRT, [25 50 75]) inf]);
cNonA = c(~isA);
acc = [mean(c(isA)), arrayfun(@(k) mean(cNonA(q == k)), 1:4)];
for g = 1:5, bar(ax, g, acc(g), 0.7, 'FaceColor', cols(g, :), 'EdgeColor', 'none'); end
set(ax, 'XTick', 1:5, 'XTickLabel', {'ANT', 'Q1', 'Q2', 'Q3', 'Q4'});  ylim(ax, [min(acc) - 0.05, 1]);
ylabel(ax, 'accuracy (incl. errors)');  title(ax, 'Raw-RT quartiles, all trials', 'FontWeight', 'normal', 'FontSize', 8);
style(ax, grid);

ax = nexttile(tl, 4, [1 2]);  axis(ax, 'off');
txt = {sprintf('Correct trials: ANT %d, Q1-Q4 %d each (residual RT: block + stimulus removed)', ...
    sum(R.lab == 1), round(mean(arrayfun(@(g) sum(R.lab == g), 2:5)))), ...
    sprintf('Median RT (ms): ANT %.0f | Q1 %.0f | Q2 %.0f | Q3 %.0f | Q4 %.0f', R.grpRT(1:5)), ...
    sprintf('Sites SNR > %.2f; %d hierarchical bootstraps (trials within block x stim, then sites), %d permutations (labels within block x stim)', R.SNR_THR, R.N_BOOT, R.N_PERM), ...
    sprintf('t0 = shared-slope logistic fit %d-%d ms; late = mean %d-%d ms', R.FIT_WIN, R.LATE_WIN)};
text(ax, 0, 0.8, txt, 'FontSize', 8, 'Color', ink, 'VerticalAlignment', 'top');

%% Areas
t = R.tC;  post = t > -100;
for ai = 1:3
    E = R.RES(ai);
    % traces
    ax = nexttile(tl);  hold(ax, 'on');
    yline(ax, 0, 'Color', grid, 'HandleVisibility', 'off');
    for g = [1 2 3 4 5]
        plot(ax, t(post), movmean(E.P(post, g), 3), 'Color', cols(g, :), 'LineWidth', 1.5, 'DisplayName', R.grpNames{g});
    end
    xlim(ax, [-100 500]);  xlabel(ax, 'time re stim (ms)');  ylabel(ax, sprintf('%s  T-D (norm.)', E.area));
    if ai == 1, legend(ax, 'Box', 'off', 'Location', 'northwest', 'FontSize', 7); end
    title(ax, sprintf('%s (n = %d sites)', E.area, E.nSites), 'FontWeight', 'normal', 'FontSize', 8);
    style(ax, grid);

    % t0
    ax = nexttile(tl);  hold(ax, 'on');
    for g = 1:6
        errorbar(ax, g, E.fit.t0(g), E.fit.t0(g) - E.boot_t0CI(1, g), E.boot_t0CI(2, g) - E.fit.t0(g), 'o', ...
            'Color', cols(g, :), 'MarkerFaceColor', cols(g, :), 'MarkerSize', 5, 'LineWidth', 1);
    end
    set(ax, 'XTick', 1:6, 'XTickLabel', {'ANT', 'Q1', 'Q2', 'Q3', 'Q4', 'NON'});  xlim(ax, [0.5 6.5]);
    ylabel(ax, 'onset t0 (ms)');
    title(ax, {sprintf('Q1-Q4 %+.0f ms, P = %.3f', E.stat(1).dt0, E.stat(1).dt0P), ...
        sprintf('ANT-NON %+.0f ms, P = %.3f', E.stat(2).dt0, E.stat(2).dt0P)}, 'FontWeight', 'normal', 'FontSize', 7);
    style(ax, grid);

    % late amplitude
    ax = nexttile(tl);  hold(ax, 'on');
    for g = 1:6
        errorbar(ax, g, E.late(g), E.late(g) - E.boot_lateCI(1, g), E.boot_lateCI(2, g) - E.late(g), 'o', ...
            'Color', cols(g, :), 'MarkerFaceColor', cols(g, :), 'MarkerSize', 5, 'LineWidth', 1);
    end
    set(ax, 'XTick', 1:6, 'XTickLabel', {'ANT', 'Q1', 'Q2', 'Q3', 'Q4', 'NON'});  xlim(ax, [0.5 6.5]);
    ylabel(ax, sprintf('T-D %d-%d ms', R.LATE_WIN));
    title(ax, {sprintf('Q1-Q4 %+.3f, P = %.3f (trend P = %.3f)', E.stat(1).dLate, E.stat(1).dLateP, E.trendLateP), ...
        sprintf('ANT-NON %+.3f, P = %.3f', E.stat(2).dLate, E.stat(2).dLateP)}, 'FontWeight', 'normal', 'FontSize', 7);
    style(ax, grid);

    % rho(score, residual RT)
    ax = nexttile(tl);  hold(ax, 'on');
    yline(ax, 0, 'Color', grid);
    yline(ax, [-1 1] * E.rhoThr, ':', 'Color', ink);
    plot(ax, t(post), E.rhoRT(post), 'Color', cQ(4, :), 'LineWidth', 1.5);
    sig = post & abs(E.rhoRT) > E.rhoThr;
    plot(ax, t(sig), E.rhoRT(sig), 'o', 'Color', cQ(4, :), 'MarkerFaceColor', cQ(4, :), 'MarkerSize', 3);
    xlim(ax, [-100 500]);  xlabel(ax, 'time re stim (ms)');  ylabel(ax, 'Spearman \rho (score, resid. RT)');
    title(ax, {'single-trial score vs residual RT', '(non-ANT; dotted = FWE 95%)'}, 'FontWeight', 'normal', 'FontSize', 7);
    style(ax, grid);

    % AUC anticipatory
    ax = nexttile(tl);  hold(ax, 'on');
    yline(ax, 0.5, 'Color', grid);
    yline(ax, 0.5 + [-1 1] * E.aucThr, ':', 'Color', ink);
    plot(ax, t(post), E.aucAnt(post), 'Color', cAnt, 'LineWidth', 1.5);
    sig = post & abs(E.aucAnt - 0.5) > E.aucThr;
    plot(ax, t(sig), E.aucAnt(sig), 'o', 'Color', cAnt, 'MarkerFaceColor', cAnt, 'MarkerSize', 3);
    xlim(ax, [-100 500]);  xlabel(ax, 'time re stim (ms)');  ylabel(ax, 'AUC score: ANT vs other');
    title(ax, {'anticipatory vs other', '(> 0.5 = stronger T-D on ANT)'}, 'FontWeight', 'normal', 'FontSize', 7);
    style(ax, grid);
end

f = fullfile(outDir, sprintf('rt_fig_%s', DATASET));
exportgraphics(fig, [f '.png'], 'Resolution', 200);
print(fig, [f '.pdf'], '-dpdf', '-vector', '-bestfit');
fprintf('Saved %s.pdf/.png\n', f);

function c = hex2rgb(h)
h = char(h);  if h(1) == '#', h = h(2:end); end
c = [hex2dec(h(1:2)) hex2dec(h(3:4)) hex2dec(h(5:6))] / 255;
end

function style(ax, grid)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'FontName', 'Arial', 'XColor', [0.32 0.32 0.31], ...
    'YColor', [0.32 0.32 0.31], 'GridColor', grid);
end
