% en_figures.m
% Figures for the elastic-net T/D decoder (en_decode.m).
% Set MONKEY = 'N' / 'F' and RULE = 'strict' / 'margin' (default 'strict').
% Output: <resultsDir>/elastic_net_decoder/en_Fig*_<MONKEY>_<RULE>.pdf/.png

if ~exist('MONKEY', 'var'), MONKEY = 'N'; end
if ~exist('RULE', 'var'), RULE = 'strict'; end
MONKEY = upper(MONKEY);
if MONKEY == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
outDir = fullfile(cfg.resultsDir, 'elastic_net_decoder');
S = load(fullfile(outDir, sprintf('en_results_%s.mat', MONKEY)));
ri = find(strcmp(S.RULES, RULE));
TIERC = [184 184 184; 102 102 102; 13 13 13] / 255;
TIERN = {'thin', 'medium', 'thick'};
CH = [200 200 200] / 255;
sfx = sprintf('_%s_%s', MONKEY, RULE);
sdF = fullfile(cfg.resultsDir, 'signed_decoder', 'sd_results.mat');

%% ---- Figure 1: selection, read-outs over time, onsets ----------------------------
f1 = figure('Units', 'centimeters', 'Position', [2 2 28 18], 'Color', 'w');
tl = tiledlayout(3, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
for ai = 1:3
    R = S.RES(ri, ai).R;
    if isempty(R) || R.tooFew
        for k = 1:5, nexttile; axis off; end
        continue;
    end
    tC = R.tC;  post = tC > -100;
    % (a) hyperparameter selection: CV accuracy vs number of units, per alpha
    ax = nexttile; hold on;
    ac = lines(numel(R.alphaGrid));
    for a = 1:numel(R.alphaGrid)
        plot(R.meanNonzero(a, :), R.meanAcc(a, :), '-o', 'Color', ac(a, :), 'MarkerSize', 2, ...
            'LineWidth', 1, 'DisplayName', sprintf('\\alpha = %.2g', R.alphaGrid(a)));
    end
    yline(R.oneSEThreshold, '--', 'Color', CH, 'LineWidth', 0.5, 'HandleVisibility', 'off');
    plot(R.selNonzero, R.selAcc, 'kp', 'MarkerFaceColor', [1 0.82 0.18], 'MarkerSize', 9, 'DisplayName', '1-SE pick');
    nice(ax, 'CV accuracy (300-500 ms)', sprintf('%s: \\alpha %.2g, %d units', R.area, R.selAlpha, R.finalNonzero), false);
    xlabel(ax, 'Units with nonzero weight', 'FontSize', 8);
    if ai == 1, legend('Box', 'off', 'Location', 'southeast', 'FontSize', 6); end
    % (b) late-weights read-out over time
    ax = nexttile; hold on;
    yline(0.5, 'Color', CH, 'LineWidth', 0.5);
    h = gobjects(1, 3);
    for t = 1:3
        h(t) = plot(tC(post), movmean(R.acc.late(post, t), 3), 'Color', TIERC(t, :), 'LineWidth', 1.5);
        yline(R.chance.late(t), ':', 'Color', TIERC(t, :), 'LineWidth', 0.5);
        sg = R.sig.late(:, t) & post;
        plot(tC(sg), 0.42 + 0.015 * t + 0 * tC(sg), '.', 'Color', TIERC(t, :), 'MarkerSize', 6);
        if isfinite(R.t50acc.late(t)), xline(R.t50acc.late(t), '-', 'Color', TIERC(t, :), 'LineWidth', 0.5); end
    end
    xline(0, 'Color', CH, 'LineWidth', 0.5);  ylim([0.4 0.85]);
    nice(ax, 'Accuracy', 'late weights, every 10 ms');
    if ai == 1, legend(h, TIERN, 'Box', 'off', 'Location', 'northwest', 'FontSize', 7); end
    % (c) per-bin refit
    ax = nexttile; hold on;
    yline(0.5, 'Color', CH, 'LineWidth', 0.5);
    if isfield(R.acc, 'tr')
        pb = R.tCb > -100;
        for t = 1:3, plot(R.tCb(pb), R.acc.tr(pb, t), 'Color', TIERC(t, :), 'LineWidth', 1.5); end
        ttl = sprintf('refit per %d-ms bin', round(R.tCb(2) - R.tCb(1)));
    else
        ttl = 'refit per bin (not run)';
    end
    xline(0, 'Color', CH, 'LineWidth', 0.5);  ylim([0.4 0.85]);
    nice(ax, 'Accuracy', ttl);
    % (d) unit-count matched late read-out
    ax = nexttile; hold on;
    yline(0.5, 'Color', CH, 'LineWidth', 0.5);
    for t = 1:3, plot(tC(post), movmean(R.acc.matched(post, t), 3), 'Color', TIERC(t, :), 'LineWidth', 1.5); end
    xline(0, 'Color', CH, 'LineWidth', 0.5);  ylim([0.4 0.85]);
    nice(ax, 'Accuracy', sprintf('matched: %d units/trial (n %s)', R.Kmatch, mat2str(R.nMatched)));
    % (e) t50 with site-bootstrap CIs: late (filled), refit (open), matched (diamond)
    ax = nexttile; hold on;
    vals = {R.t50acc.late, [], R.t50acc.matched};  cis = {R.boot.late.ciAcc, [], []};
    if isfield(R.t50acc, 'tr'), vals{2} = R.t50acc.tr;  cis{2} = R.boot.tr.ciAcc; end
    off = [-0.18 0 0.18];  mk = {'o', 'o', 'd'};
    for v = 1:3
        if isempty(vals{v}), continue; end
        for t = 1:3
            x = t + off(v);
            if ~isempty(cis{v}), plot([x x], cis{v}(:, t), '-', 'Color', TIERC(t, :), 'LineWidth', 1); end
            if v == 2, fc = 'w'; else, fc = TIERC(t, :); end
            plot(x, vals{v}(t), mk{v}, 'MarkerFaceColor', fc, 'MarkerEdgeColor', TIERC(t, :), 'MarkerSize', 4.5);
        end
    end
    set(ax, 'XTick', 1:3, 'XTickLabel', TIERN);  xlim([0.5 3.5]);
    ttl = sprintf('thin-thick P: boot %.3f, perm %.3f', R.boot.late.pAcc(1), R.tierPerm.late.p(1));
    nice(ax, 't50 (ms)', ttl, false);
end
title(tl, sprintf(['Monkey %s - elastic-net T/D decoder (%s RF rule), trained on all widths, tested per width. ' ...
    't50: late weights (filled), per-bin refit (open), unit-matched (diamond)'], MONKEY, RULE), 'FontSize', 9);
save_fig(f1, fullfile(outDir, ['en_Fig1' sfx]));

%% ---- Figure 2: comparison with the diagonal-LDA signed decoder ------------------
if exist(sdF, 'file')
    O = load(sdF);
    oi = find(strcmp(O.RULES, RULE));
    f2 = figure('Units', 'centimeters', 'Position', [2 2 22 12], 'Color', 'w');
    tl = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for ai = 1:3
        R = S.RES(ri, ai).R;  ax = nexttile; hold on;
        if isempty(oi) || isempty(R) || R.tooFew || O.RES(oi, ai).R.tooFew, axis off; continue; end
        Ro = O.RES(oi, ai).R;
        b = bar(1:3, [Ro.t50acc.late; R.t50acc.late]', 'grouped', 'EdgeColor', 'none');
        b(1).FaceColor = [0.7 0.7 0.7];  b(2).FaceColor = [0.1 0.1 0.1];
        set(ax, 'XTick', 1:3, 'XTickLabel', TIERN);
        nice(ax, 't50, late weights (ms)', sprintf('%s: LDA %d units, EN %d units', R.area, ...
            round(mean(Ro.acc.nSel)), R.finalNonzero), false);
        if ai == 1, legend(b, {'diag. LDA + t-test selection', 'elastic net'}, 'Box', 'off', ...
                'Location', 'northwest', 'FontSize', 6); end
    end
    for ai = 1:3
        R = S.RES(ri, ai).R;  ax = nexttile; hold on;
        if isempty(oi) || isempty(R) || R.tooFew || O.RES(oi, ai).R.tooFew, axis off; continue; end
        Ro = O.RES(oi, ai).R;  post = R.tC > -100;
        yline(0.5, 'Color', CH, 'LineWidth', 0.5);
        for t = [1 3]
            plot(Ro.tC(post), movmean(Ro.acc.acc_late(post, t), 3), ':', 'Color', TIERC(t, :), 'LineWidth', 1.2);
            plot(R.tC(post), movmean(R.acc.late(post, t), 3), '-', 'Color', TIERC(t, :), 'LineWidth', 1.5);
        end
        xline(0, 'Color', CH, 'LineWidth', 0.5);  ylim([0.4 0.85]);
        nice(ax, 'Accuracy', sprintf('%s thin/thick: LDA dotted, EN solid', R.area));
    end
    title(tl, sprintf('Monkey %s (%s) - elastic net vs previous signed decoder', MONKEY, RULE), 'FontSize', 9);
    save_fig(f2, fullfile(outDir, ['en_Fig2' sfx]));
end

% =============================================================================
function nice(ax, yl, ttl, isTime)
if nargin < 4, isTime = true; end
set(ax, 'FontName', 'Arial', 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
ylabel(ax, yl, 'FontSize', 8);  title(ax, ttl, 'FontWeight', 'normal', 'FontSize', 8);
if isTime, xlabel(ax, 'Time from array onset (ms)', 'FontSize', 8);  xlim(ax, [-100 500]); end
end

function save_fig(f, base)
for a = findall(f, 'Type', 'axes')', a.Toolbar.Visible = 'off'; end
exportgraphics(f, [base '.pdf'], 'ContentType', 'vector');
exportgraphics(f, [base '.png'], 'Resolution', 200);
fprintf('saved %s.pdf/.png\n', base);
end
