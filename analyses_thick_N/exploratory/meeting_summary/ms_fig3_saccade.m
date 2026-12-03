%% ms_fig3_saccade.m
% Meeting summary, item 3: saccade timing vs the speed of attentional enhancement
% (monkey N, lines + thick2). Uses sacc_times_N.mat (extract_sacc_times_N.m),
% rtm_<ds>_<all|nonant>.mat (rt_q25_matched.m: fastest vs slowest 25% of RT within
% each stimulus, one fixed site x image unit set) and en_nature_stats.txt.
S = ms_style();
rtDir = fullfile(S.root, 'results_thick', 'saccade_rt');
ST = load(fullfile(rtDir, 'sacc_times_N.mat'), 'S');  ST = ST.S;
dsets = {'lines', 'thick2'};  vars = {'all', 'nonant'};
for i = 1:2
    for j = 1:2
        Q.(dsets{i}).(vars{j}) = load(fullfile(rtDir, sprintf('rtm_%s_%s.mat', dsets{i}, vars{j})));
    end
end
dsCol = struct('lines', [0.35 0.35 0.35], 'thick2', [0.55 0.30 0.65]);

f = figure('Units', 'centimeters', 'Position', [2 2 32 17], 'Color', 'w', 'Visible', 'off');

%% ---- a: timeline ----
ax = ms_axes(f, [0.06 0.50 0.52 0.31], S);
edges = 0:20:1100;
yTop = 0;
for i = 1:2
    ds = dsets{i};  s = ST.(ds);
    ok = s.correct == 1 & isfinite(s.sacc_ms);
    c = histcounts(s.sacc_ms(ok), edges, 'Normalization', 'probability');
    c = c / max(c) * 0.9;
    xx = repelem(edges, 2);  yy = [0 repelem(c, 2) 0];
    patch(ax, xx, yy, dsCol.(ds), 'FaceAlpha', 0.25, 'EdgeColor', dsCol.(ds), 'LineWidth', 1);
    medS(i) = median(s.sacc_ms(ok)); %#ok<SAGROW>
end
% attention onsets: thick2 (elastic net, thick..thin range) and lines (matched T-D, fast/slow mean)
ON = parse_onsets(fullfile(S.root, 'results_thick', 'elastic_net_decoder', 'en_nature_stats.txt'));
for a = 1:3
    y = 1.0 + 0.32 * (4 - a);
    o = ON.(S.area{a});
    plot(ax, [o(3) o(1)], [y y] + 0.06, '-', 'Color', dsCol.thick2, 'LineWidth', 4);
    tl = mean(Q.lines.all.RES(a).R.t0all);
    plot(ax, tl, y - 0.06, 'o', 'MarkerSize', 7, 'MarkerFaceColor', dsCol.lines, 'MarkerEdgeColor', 'w');
    text(ax, -15, y, S.area{a}, 'HorizontalAlignment', 'right', 'FontName', S.font, 'FontSize', 10, 'FontWeight', 'bold');
end
plot(ax, [0 0], [0 2.3], '-', 'Color', S.ink, 'LineWidth', 1);
plot(ax, [500 500], [0 2.3], '--', 'Color', S.ink, 'LineWidth', 1);
text(ax, 5, 2.25, 'stimulus', 'FontName', S.font, 'FontSize', 9, 'VerticalAlignment', 'top');
text(ax, 505, 2.25, 'go signal (fixed 500 ms)', 'FontName', S.font, 'FontSize', 9, 'VerticalAlignment', 'top');
text(ax, 270, 2.25, 'attention onset', 'FontName', S.font, 'FontSize', 9, 'VerticalAlignment', 'top', 'Color', S.grey);
text(ax, 720, 0.75, sprintf('saccades\nmedian %.0f / %.0f ms', medS), 'FontName', S.font, 'FontSize', 9, 'Color', S.ink);
tOn = mean(cellfun(@(a) mean(ON.(a)), S.area));
annotation(f, 'doublearrow', ax.Position(1) + ax.Position(3) * ([tOn median(medS)] + 100) / 1200, ...
    ax.Position(2) + ax.Position(4) * [1 1] * 0.85 / 2.3, 'Color', [0.3 0.3 0.3], 'Head1Length', 6, 'Head2Length', 6, ...
    'Head1Width', 6, 'Head2Width', 6, 'LineWidth', 0.8);
text(ax, mean([tOn median(medS)]), 0.92, sprintf('~%.0f ms', median(medS) - tOn), 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', 'FontName', S.font, 'FontSize', 9, 'Color', [0.3 0.3 0.3]);
xlim(ax, [-100 1100]);  ylim(ax, [0 2.3]);
set(ax, 'YTick', [], 'YColor', 'none', 'XTick', 0:100:1100);
xlabel(ax, 'Time from stimulus onset (ms)');
hl = [plot(ax, nan, nan, '-', 'Color', dsCol.thick2, 'LineWidth', 4), ...
      plot(ax, nan, nan, 'o', 'MarkerFaceColor', dsCol.lines, 'MarkerEdgeColor', 'w', 'MarkerSize', 7), ...
      patch(ax, nan, nan, dsCol.lines, 'FaceAlpha', 0.25, 'EdgeColor', dsCol.lines), ...
      patch(ax, nan, nan, dsCol.thick2, 'FaceAlpha', 0.25, 'EdgeColor', dsCol.thick2)];
legend(ax, hl, {'thick2 onset (thick \rightarrow thin)', 'lines onset', 'lines saccades', 'thick2 saccades'}, ...
    'Position', [0.075 0.53 0.15 0.08], 'Box', 'off', 'FontSize', 8);
ms_letter(f, ax, 'a', S, 0.04);

%% ---- b: RT re go ----
ax = ms_axes(f, [0.67 0.50 0.30 0.31], S);
e2 = -100:10:400;
patch(ax, [-100 100 100 -100], [0 0 1 1] * 0.13, [0.95 0.95 0.95], 'EdgeColor', 'none');
for i = 1:2
    ds = dsets{i};  s = ST.(ds);
    ok = s.correct == 1 & isfinite(s.rt_go_ms);
    c = histcounts(s.rt_go_ms(ok), e2, 'Normalization', 'probability');
    stairs(ax, e2, [c c(end)], '-', 'Color', dsCol.(ds), 'LineWidth', 1.5);
    pAnt(i) = mean(s.rt_go_ms(ok) < 100); %#ok<SAGROW>
end
text(ax, 0, 0.125, sprintf('anticipatory\n(<100 ms)'), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
    'FontName', S.font, 'FontSize', 8, 'Color', S.grey);
text(ax, 390, 0.12, sprintf('lines: %.0f%% anticipatory', 100 * pAnt(1)), 'HorizontalAlignment', 'right', 'FontName', S.font, 'FontSize', 8.5, 'Color', dsCol.lines);
text(ax, 390, 0.105, sprintf('thick2: %.0f%% anticipatory', 100 * pAnt(2)), 'HorizontalAlignment', 'right', 'FontName', S.font, 'FontSize', 8.5, 'Color', dsCol.thick2);
xlim(ax, [-100 400]);  ylim(ax, [0 0.13]);
xlabel(ax, 'Saccade latency re go signal (ms)');  ylabel(ax, 'Fraction of correct trials');
title(ax, 'Fixed delay \rightarrow bimodal RT', 'FontSize', 10, 'FontWeight', 'normal');
ms_letter(f, ax, 'b', S, 0.045);

%% ---- c: onset shift fast - slow ----
conds = {'lines', 'all'; 'lines', 'nonant'; 'thick2', 'all'; 'thick2', 'nonant'};
condLab = {'lines, all', 'lines, no antic.', 'thick2, all', 'thick2, no antic.'};
condMk = {'o', 'o', 's', 's'};  condFill = [1 0 1 0];
ax = ms_axes(f, [0.06 0.105 0.25 0.29], S);
axL = ms_axes(f, [0.37 0.105 0.20 0.29], S);
for a = 1:3
    for k = 1:4
        R = Q.(conds{k, 1}).(conds{k, 2}).RES(a).R;
        y = (4 - a) * 5 - k + 0.5;
        col = dsCol.(conds{k, 1});
        fc = col;  if ~condFill(k), fc = 'w'; end
        d = R.dT0all - R.nullMean.dT0all;
        plot(ax, R.CI_dT0all, [y y], '-', 'Color', col, 'LineWidth', 1.2);
        plot(ax, d, y, condMk{k}, 'MarkerSize', 6, 'MarkerEdgeColor', col, 'MarkerFaceColor', fc, 'LineWidth', 1);
        text(ax, 175, y, pstr(R.P_dT0all), 'FontName', S.font, 'FontSize', 7.5, 'Color', col, 'HorizontalAlignment', 'right');
        dl = R.dLateAll - R.nullMean.dLateAll;
        plot(axL, [0 dl], [y y], '-', 'Color', col, 'LineWidth', 1.2);
        plot(axL, dl, y, condMk{k}, 'MarkerSize', 6, 'MarkerEdgeColor', col, 'MarkerFaceColor', fc, 'LineWidth', 1);
        text(axL, 0.068, y, pstr(R.P_dLateAll), 'FontName', S.font, 'FontSize', 7.5, 'Color', col, 'HorizontalAlignment', 'right');
    end
end
for A = [ax axL]
    yl = [-0.2 15];
    plot(A, [0 0], yl, '-', 'Color', S.light, 'LineWidth', 0.6);
    for a = 1:2, plot(A, A.XLim, [1 1] * (5 * a - 0.2), ':', 'Color', S.light); end
    ylim(A, yl);
end
xlim(ax, [-250 180]);  xlim(axL, [-0.04 0.07]);
set(ax, 'YTick', [2 7 12], 'YTickLabel', fliplr(S.area), 'FontSize', 9);
set(axL, 'YTick', [2 7 12], 'YTickLabel', fliplr(S.area));
xlabel(ax, 'Onset fast - slow (ms)');  xlabel(axL, 'Late T-D fast - slow');
title(ax, {'Fast saccades: earlier attention?'}, 'FontSize', 10, 'FontWeight', 'normal');
title(axL, {'... or stronger attention?'}, 'FontSize', 10, 'FontWeight', 'normal');
hh = gobjects(4, 1);
for k = 1:4
    col = dsCol.(conds{k, 1});  fc = col;  if ~condFill(k), fc = 'w'; end
    hh(k) = plot(axL, nan, nan, condMk{k}, 'MarkerEdgeColor', col, 'MarkerFaceColor', fc, 'MarkerSize', 6);
end
legend(axL, hh, condLab, 'Position', [0.575 0.28 0.09 0.1], 'Box', 'off', 'FontSize', 7.5);
ms_letter(f, ax, 'c', S, 0.045);  ms_letter(f, axL, 'd', S, 0.02);

%% ---- e/f: two examples ----
ex = {'lines', 'all', 2, 'lines V4, all trials'; 'thick2', 'all', 3, 'thick2 IT, all trials'};
for e = 1:2
    q = Q.(ex{e, 1}).(ex{e, 2});  R = q.RES(ex{e, 3}).R;
    ax = ms_axes(f, [0.71 + (e - 1) * 0.15, 0.105, 0.115, 0.29], S);
    plot(ax, [-100 500], [0 0], '-', 'Color', S.light, 'LineWidth', 0.5);
    hS = plot(ax, q.tC, movmean(R.Pall(:, 2), 3), '-', 'Color', S.slow, 'LineWidth', 1.5);
    hF = plot(ax, q.tC, movmean(R.Pall(:, 1), 3), '-', 'Color', S.fast, 'LineWidth', 1.5);
    xlim(ax, [-100 500]);  set(ax, 'XTick', 0:200:400);
    title(ax, ex{e, 4}, 'FontSize', 9, 'FontWeight', 'normal');
    xlabel(ax, 'Time (ms)');
    if e == 1
        ylabel(ax, 'T - D (norm.)');
        legend(ax, [hF hS], {'fastest 25%', 'slowest 25%'}, 'Location', 'northwest', 'Box', 'off', 'FontSize', 7.5);
        ms_letter(f, ax, 'e', S, 0.045);
        text(ax, 490, min(ylim(ax)) + 0.003, sprintf('\\Deltat_0 %+.0f ms', R.dT0all), 'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'bottom', 'FontName', S.font, 'FontSize', 8);
    else
        text(ax, 490, min(ylim(ax)) + 0.005, sprintf('late %+.3f', R.dLateAll), 'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'bottom', 'FontName', S.font, 'FontSize', 8);
    end
end

ms_header(f, S, '3  Saccade timing vs attentional enhancement (monkey N)', ...
    ['Attention emerges 150-270 ms after the stimulus, long before the fixed go signal (500 ms) and ~450 ms before the saccade. ' ...
     'Fast saccades: earlier onset in lines (anticipatory trials) and a larger late effect in thick2; no difference in propagation speed.']);
annotation(f, 'textbox', [0.02 0.0 0.96 0.03], 'String', ...
    ['c, d: fastest vs slowest 25% of RT within each stimulus, same site x image units in both groups; values = observed minus permutation-null mean; ' ...
     'bars c = 95% hierarchical bootstrap CI; P = permutation. Correct trials only.'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey);
ms_save(f, S, 'Fig3_saccade_vs_attention');
close(f);
fprintf('median saccade re stim lines %.0f thick2 %.0f; antic %s\n', medS, mat2str(pAnt, 3));

function ON = parse_onsets(file)
% thick2 elastic-net t0 thin/medium/thick, monkey N, margin rule
txt = fileread(file);
tok = regexp(txt, 'N (V1|V4|IT) margin: t0 thin/medium/thick \[([^\]]*)\]', 'tokens');
for i = 1:numel(tok), ON.(tok{i}{1}) = str2num(tok{i}{2}); end %#ok<ST2NM>
end

function s = pstr(p)
if p < 0.001, s = 'P<.001'; elseif p < 0.01, s = strrep(sprintf('P=%.3f', p), '0.', '.'); else, s = strrep(sprintf('P=%.2f', p), '0.', '.'); end
end
