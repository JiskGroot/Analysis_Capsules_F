% sd_figures.m
% Figures for the signed target/distractor decoder (sd_decode.m).
% Set MONKEY = 'N' / 'F' and RULE = 'strict' / 'margin' (default 'strict').
% Output: <resultsDir>/signed_decoder/sd_Fig*_<MONKEY>_<RULE>.pdf/.png

if ~exist('MONKEY', 'var'), MONKEY = 'N'; end
if ~exist('RULE', 'var'), RULE = 'strict'; end
MONKEY = upper(MONKEY);
if MONKEY == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
outDir = fullfile(cfg.resultsDir, 'signed_decoder');
S = load(fullfile(outDir, 'sd_results.mat'));
ri = find(strcmp(S.RULES, RULE));
TIERC = [184 184 184; 102 102 102; 13 13 13] / 255;
TIERN = {'thin', 'medium', 'thick'};
CH = [200 200 200] / 255;
sfx = sprintf('_%s_%s', MONKEY, RULE);
oldF = fullfile(cfg.resultsDir, 'region_fig', 'region_results.mat');

%% ---- Figure 1: accuracy, d', t50, matched, quarters ------------------------------
f1 = figure('Units', 'centimeters', 'Position', [2 2 26 18], 'Color', 'w');
tl = tiledlayout(3, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
for ai = 1:3
    R = S.RES(ri, ai).R;
    if R.tooFew
        for k = 1:5, nexttile; axis off; end
        title(tl.Children(1), sprintf('%s: too few units', R.area)); continue;
    end
    tC = R.tC;  post = tC > -100;
    % (a) accuracy, trained 10-ms decoder
    ax = nexttile; hold on;
    yline(0.5, 'Color', CH, 'LineWidth', 0.5);
    h = gobjects(1, 3);
    for t = 1:3
        h(t) = plot(tC(post), movmean(R.acc.acc_tr10(post, t), 3), 'Color', TIERC(t, :), 'LineWidth', 1.5);
        yline(R.chance.tr10(t), ':', 'Color', TIERC(t, :), 'LineWidth', 0.5);
        sg = R.sig.tr10(:, t) & post;
        plot(tC(sg), 0.42 + 0.015 * t + 0 * tC(sg), '.', 'Color', TIERC(t, :), 'MarkerSize', 6);
    end
    xline(0, 'Color', CH, 'LineWidth', 0.5);
    nice(ax, 'Accuracy', sprintf('%s  (%d units)', R.area, round(mean(R.acc.nSel))));
    ylim([0.4 0.85]);
    if ai == 1, legend(h, TIERN, 'Box', 'off', 'Location', 'northwest', 'FontSize', 7); end
    % (b) d' of the decision variable
    ax = nexttile; hold on;
    yline(0, 'Color', CH, 'LineWidth', 0.5);
    for t = 1:3, plot(tC(post), movmean(R.acc.dp_tr10(post, t), 3), 'Color', TIERC(t, :), 'LineWidth', 1.5); end
    xline(0, 'Color', CH, 'LineWidth', 0.5);
    nice(ax, 'd''', 'decision variable');
    % (c) t50 with site-bootstrap CI: accuracy (filled) and d' (open), trained & fixed-late
    ax = nexttile; hold on;
    xs = [1 2 3];  off = [-0.2 -0.07 0.07 0.2];
    vals = {R.t50acc.tr10, R.t50dp.tr10, R.t50acc.late, R.t50dp.late};
    cis  = {R.boot.tr10.ciAcc, R.boot.tr10.ciDp, R.boot.late.ciAcc, R.boot.late.ciDp};
    mk   = {'o', 's', 'o', 's'};  fil = [1 0 1 0];
    for v = 1:4
        for t = 1:3
            x = xs(t) + off(v);
            plot([x x], cis{v}(:, t), '-', 'Color', TIERC(t, :), 'LineWidth', 1);
            if fil(v), fc = TIERC(t, :); else, fc = 'w'; end
            if v > 2, ms = 4; else, ms = 5; end
            plot(x, vals{v}(t), mk{v}, 'MarkerFaceColor', fc, 'MarkerEdgeColor', TIERC(t, :), 'MarkerSize', ms);
        end
    end
    set(ax, 'XTick', 1:3, 'XTickLabel', TIERN);  xlim([0.5 3.5]);
    nice(ax, 't50 (ms)', sprintf('P_{thin-thick}: acc %.3f, d'' %.3f', R.boot.tr10.pAcc(1), R.boot.tr10.pDp(1)), false);
    % (d) unit-count matched accuracy
    ax = nexttile; hold on;
    yline(0.5, 'Color', CH, 'LineWidth', 0.5);
    for t = 1:3, plot(tC(post), movmean(R.acc.accM_tr10(post, t), 3), 'Color', TIERC(t, :), 'LineWidth', 1.5); end
    xline(0, 'Color', CH, 'LineWidth', 0.5);
    nice(ax, 'Accuracy', sprintf('matched: %d units/trial (n trials %s)', round(mean(R.acc.Kmatch)), mat2str(round(R.acc.nMatched))));
    ylim([0.4 0.85]);
    % (e) time quarters (train = test quarter)
    ax = nexttile; hold on;
    yline(0.5, 'Color', CH, 'LineWidth', 0.5);
    q = zeros(4, 3);
    for t = 1:3, q(:, t) = diag(R.acc.quart(:, :, t)); end
    b = bar(1:4, q, 'grouped', 'EdgeColor', 'none', 'BarWidth', 0.8);
    for t = 1:3, b(t).FaceColor = TIERC(t, :); end
    set(ax, 'XTick', 1:4, 'XTickLabel', {'0-125', '125-250', '250-375', '375-500'});
    ylim([0.4 0.85]);  nice(ax, 'Accuracy', 'time quarters', false);  xlabel(ax, 'ms', 'FontSize', 8);
end
title(tl, sprintf('Monkey %s - signed T/D decoder (%s RF rule), trained on all widths, tested per width', MONKEY, RULE), 'FontSize', 9);
save_fig(f1, fullfile(outDir, ['sd_Fig1' sfx]));

%% ---- Figure 2: time resolution / decoder variants + temporal generalisation -----------
f2 = figure('Units', 'centimeters', 'Position', [2 2 26 18], 'Color', 'w');
tl = tiledlayout(3, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
VAR = {'tr10', 'tr20', 'tr50', 'late', 'tmpl'};
VARN = {'10 ms', '20 ms', '50 ms', 'fixed 300-500', 'template (w=\pm1)'};
VARC = [0 0 0; 0.35 0.35 0.35; 0.65 0.65 0.65; 0.15 0.45 0.75; 0.85 0.45 0.1];
for ai = 1:3
    R = S.RES(ri, ai).R;
    if R.tooFew, for k = 1:5, nexttile; axis off; end, continue; end
    for t = [1 3]
        ax = nexttile; hold on;  yline(0.5, 'Color', CH, 'LineWidth', 0.5);
        hv = gobjects(1, numel(VAR));
        for v = 1:numel(VAR)
            if any(strcmp(VAR{v}, {'tr20', 'tr50'})), tt = R.tCb.(VAR{v}); y = R.acc.(['acc_' VAR{v}])(:, t);
            else, tt = R.tC; y = movmean(R.acc.(['acc_' VAR{v}])(:, t), 3); end
            hv(v) = plot(tt(tt > -100), y(tt > -100), 'Color', VARC(v, :), 'LineWidth', 1.2);
        end
        xline(0, 'Color', CH, 'LineWidth', 0.5);  ylim([0.4 0.85]);
        nice(ax, 'Accuracy', sprintf('%s %s', R.area, TIERN{t}));
        if ai == 1 && t == 1, legend(hv, VARN, 'Box', 'off', 'Location', 'northwest', 'FontSize', 6); end
    end
    % t50 per variant
    ax = nexttile; hold on;
    for v = 1:numel(VAR)
        plot((1:3) + (v - 3) * 0.08, R.t50acc.(VAR{v}), 'o-', 'Color', VARC(v, :), 'MarkerFaceColor', VARC(v, :), 'MarkerSize', 4, 'LineWidth', 0.8);
    end
    set(ax, 'XTick', 1:3, 'XTickLabel', TIERN);  xlim([0.5 3.5]);  nice(ax, 't50 acc (ms)', 'per variant', false);
    % temporal generalisation thin / thick
    nG = size(R.acc.gen, 1);  tg = (0:nG - 1) * 50 - 200 + 25;
    for t = [1 3]
        ax = nexttile;
        imagesc(tg, tg, R.acc.gen(:, :, t)', [0.4 0.8]);  axis xy square;  colormap(ax, flipud(gray));
        xlabel('train (ms)');  ylabel('test (ms)');  title(sprintf('%s gen. %s', R.area, TIERN{t}), 'FontWeight', 'normal');
        set(ax, 'FontName', 'Arial', 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
        if t == 3, cb = colorbar; cb.Label.String = 'accuracy'; end
    end
end
title(tl, sprintf('Monkey %s - time resolution and decoder variants (%s)', MONKEY, RULE), 'FontSize', 9);
save_fig(f2, fullfile(outDir, ['sd_Fig2' sfx]));

%% ---- Figure 3: comparison with the previous region decoder (pseudo-populations) ------
if exist(oldF, 'file')
    O = load(oldF);
    f3 = figure('Units', 'centimeters', 'Position', [2 2 20 7], 'Color', 'w');
    tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for ai = 1:3
        R = S.RES(ri, ai).R;  ax = nexttile; hold on;
        if R.tooFew || ~isfield(O.RES(ai).R, 'accAtt'), axis off; continue; end
        lm = R.tC > 300 & R.tC < 500;  lo = O.tC > 300 & O.tC < 500;
        % effect relative to each decoder's own familywise chance level
        newE = (mean(R.acc.acc_tr10(lm, :), 1) - 0.5) ./ (R.chance.tr10 - 0.5);
        oldE = (mean(O.RES(ai).R.accAtt(lo, :), 1) - 0.5) ./ (O.RES(ai).R.chanceAtt - 0.5);
        b = bar(1:3, [oldE; newE]', 'grouped', 'EdgeColor', 'none');
        b(1).FaceColor = [0.7 0.7 0.7];  b(2).FaceColor = [0.1 0.1 0.1];
        yline(1, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.5);
        set(ax, 'XTick', 1:3, 'XTickLabel', TIERN);
        nice(ax, '(acc - 0.5) / (chance_{95} - 0.5)', sprintf('%s: old n=%d, new n=%d', R.area, O.RES(ai).R.nUnits, round(mean(R.acc.nSel))), false);
        if ai == 1, legend(b, {'region LDA (pseudo-pop.)', 'signed decoder (single trial)'}, 'Box', 'off', 'Location', 'northwest', 'FontSize', 6); end
    end
    title(tl, sprintf('Monkey %s - late (300-500 ms) decoding relative to permutation chance; >1 = significant', MONKEY), 'FontSize', 9);
    save_fig(f3, fullfile(outDir, ['sd_Fig3' sfx]));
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
