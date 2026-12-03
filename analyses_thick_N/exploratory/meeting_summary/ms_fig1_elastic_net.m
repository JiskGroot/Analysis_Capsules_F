%% ms_fig1_elastic_net.m
% Meeting summary, item 1: elastic-net decoder vs the previous signed (diag-LDA)
% decoder on thick2, both monkeys, 'margin' RF rule (the main rule of en_nature).
% Accuracy = per-10-ms-bin cross-validated accuracy of the late-window (300-500 ms)
% weights applied to every bin (EN: acc.late, SD: acc.acc_late), so the two
% decoders are compared on the same quantity. Onsets = en_nature t0 (shared-slope
% logistic on image-mean decoder output) parsed from en_nature_stats.txt.
S = ms_style();
RULE = 'margin';
mks = {'N', 'F'};
resDir = struct('N', fullfile(S.root, 'results_thick'), 'F', fullfile(S.root, 'results_thick_F'));

%% ---- load ----
D = struct();
for m = 1:2
    M = mks{m};
    E  = load(fullfile(resDir.(M), 'elastic_net_decoder', sprintf('en_results_%s.mat', M)), 'RES');
    SD = load(fullfile(resDir.(M), 'signed_decoder', 'sd_results.mat'), 'RES');
    for a = 1:3
        re = pick_rule(E.RES, RULE, a);  rs = pick_rule(SD.RES, RULE, a);
        D.(M)(a).tE = re.tC;  D.(M)(a).accE = re.acc.late;
        D.(M)(a).tS = rs.tC;  D.(M)(a).accS = rs.acc.acc_late;
        lw = @(t) t > 300 & t < 500;
        D.(M)(a).lateE = mean(re.acc.late(lw(re.tC), :), 1);
        D.(M)(a).lateS = mean(rs.acc.acc_late(lw(rs.tC), :), 1);
        D.(M)(a).nUnitsE = re.finalNonzero;  D.(M)(a).nCand = re.nCand;
    end
end
ON = parse_onsets(fullfile(S.root, 'results_thick', 'elastic_net_decoder', 'en_nature_stats.txt'), RULE);

%% ---- figure ----
f = figure('Units', 'centimeters', 'Position', [2 2 32 16], 'Color', 'w', 'Visible', 'off');
gain = struct();
for m = 1:2
    M = mks{m};
    y0 = 0.535 - (m - 1) * 0.42;  h = 0.29;
    for a = 1:3
        ax = ms_axes(f, [0.075 + (a - 1) * 0.13, y0, 0.11, h], S);
        d = D.(M)(a);
        sm = @(y) movmean(mean(y, 2), 3);
        plot(ax, [-100 500], [0.5 0.5], '-', 'Color', S.light, 'LineWidth', 0.5);
        plot(ax, [0 0], [0.4 0.85], '-', 'Color', S.light, 'LineWidth', 0.5);
        patch(ax, [300 500 500 300], [0.4 0.4 0.85 0.85], [0.93 0.95 0.98], 'EdgeColor', 'none');
        hS = plot(ax, d.tS, sm(d.accS), '-', 'Color', S.sd, 'LineWidth', 1.6);
        hE = plot(ax, d.tE, sm(d.accE), '-', 'Color', S.en, 'LineWidth', 1.8);
        uistack(findobj(ax, 'Type', 'patch'), 'bottom');
        xlim(ax, [-100 500]);  ylim(ax, [0.4 0.85]);
        set(ax, 'XTick', 0:200:400, 'YTick', 0.4:0.1:0.8);
        title(ax, S.area{a}, 'FontSize', 11, 'FontWeight', 'bold');
        if a == 1
            ylabel(ax, 'Decoding accuracy');
            text(ax, -390, 0.625, sprintf('Monkey %s', M), 'Rotation', 90, 'FontName', S.font, ...
                'FontSize', 12, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'Color', S.mk.(M));
            ms_letter(f, ax, char('a' + (m - 1) * 3), S, 0.05);
        else
            set(ax, 'YTickLabel', []);
        end
        if m == 2, xlabel(ax, 'Time from stimulus (ms)'); end
        text(ax, 490, 0.42, sprintf('%d of %d units', d.nUnitsE, d.nCand), 'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'bottom', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.en);
        if m == 1 && a == 1
            legend(ax, [hE hS], {'elastic net', 'previous decoder'}, 'Location', 'northwest', ...
                'Box', 'off', 'FontSize', 8);
        end
        gain.(M)(a, :) = d.lateE - d.lateS;
    end

    % ---- b/e: late-window accuracy, previous -> elastic net, per width ----
    ax = ms_axes(f, [0.505, y0, 0.19, h], S);
    off = [-0.22 0 0.22];
    for a = 1:3
        d = D.(M)(a);
        for t = 1:3
            x = a + off(t);
            plot(ax, [x x], [d.lateS(t) d.lateE(t)], '-', 'Color', S.tier(t, :), 'LineWidth', 1.3);
            plot(ax, x, d.lateS(t), 'o', 'MarkerSize', 5, 'MarkerEdgeColor', S.tier(t, :), 'MarkerFaceColor', 'w', 'LineWidth', 1);
            plot(ax, x, d.lateE(t), 'o', 'MarkerSize', 5.5, 'MarkerEdgeColor', S.tier(t, :), 'MarkerFaceColor', S.tier(t, :));
        end
        gv = round(mean(gain.(M)(a, :)), 2);  if gv == 0, gv = 0; end
        text(ax, a, 0.835, strrep(sprintf('%+.2f', gv), '+0.00', '0.00'), 'HorizontalAlignment', 'center', ...
            'FontName', S.font, 'FontSize', 9, 'FontWeight', 'bold', 'Color', S.en);
    end
    plot(ax, [0.5 3.5], [0.5 0.5], '-', 'Color', S.light, 'LineWidth', 0.5);
    xlim(ax, [0.5 3.5]);  ylim(ax, [0.45 0.86]);
    set(ax, 'XTick', 1:3, 'XTickLabel', S.area, 'YTick', 0.5:0.1:0.8);
    ylabel(ax, 'Accuracy 300-500 ms');
    if m == 1
        title(ax, {'Late accuracy: previous \rightarrow elastic net'}, 'FontSize', 10, 'FontWeight', 'normal');
        text(ax, 0.6, 0.47, 'o previous   \bullet elastic net   (thin / medium / thick)', 'FontName', S.font, ...
            'FontSize', 7.5, 'Color', S.grey);
    end
    ms_letter(f, ax, char('b' + (m - 1) * 3), S, 0.045);

    % ---- c/f: attention onset per width (elastic net) ----
    ax = ms_axes(f, [0.775, y0, 0.20, h], S);
    for a = 1:3
        o = ON.(M).(S.area{a});
        for t = 1:3
            x = a + off(t);
            if isfinite(o.t0(t))
                plot(ax, [x x], o.ci(t, :), '-', 'Color', S.tier(t, :), 'LineWidth', 1.3);
                plot(ax, x, o.t0(t), 'o', 'MarkerSize', 6, 'MarkerEdgeColor', 'w', 'MarkerFaceColor', S.tier(t, :));
            else
                text(ax, x, 125, 'n.d.', 'Rotation', 90, 'FontName', S.font, 'FontSize', 7, 'Color', S.grey);
            end
        end
        plot(ax, a + off([1 1 3 3]), [372 380 380 372], '-', 'Color', S.ink, 'LineWidth', 0.6);
        if isfinite(o.d)
            lab = sprintf('%+.0f ms %s', o.d, stars(o.p));
        else
            lab = 'thin n.d.';
        end
        text(ax, a, 392, lab, 'HorizontalAlignment', 'center', 'FontName', S.font, 'FontSize', 8.5);
    end
    xlim(ax, [0.5 3.5]);  ylim(ax, [100 410]);
    set(ax, 'XTick', 1:3, 'XTickLabel', S.area, 'YTick', 100:100:400);
    ylabel(ax, 'Attention onset t_0 (ms)');
    if m == 1, title(ax, 'Onset by width (elastic net)', 'FontSize', 10, 'FontWeight', 'normal'); end
    ms_letter(f, ax, char('c' + (m - 1) * 3), S, 0.045);
end

gN = mean(gain.N, 2);  gF = mean(gain.F, 2);
ms_header(f, S, '1  Elastic-net decoder (thick2): clear, width-dependent attention in Nilson, weak in Figaro', ...
    sprintf(['Nilson: thin objects get attention 30-70 ms later than thick in V1, V4 and IT. Figaro: only V4 (thin V1 not decodable).  ' ...
    'Versus the previous decoder: same accuracy with about half the units (Nilson), a gain only in Figaro IT (%+.2f).'], gF(3)));
annotation(f, 'textbox', [0.02 0.0 0.96 0.03], 'String', ...
    ['Accuracy: cross-validated, late-window (300-500 ms) weights applied to every 10-ms bin, mean over widths, 30-ms smoothing. ' ...
     'Onset: logistic t_0 on image-mean decoder output, 95% image-bootstrap CI, image-label permutation P. RF rule: margin (0.5 deg).'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'Interpreter', 'tex');

ms_save(f, S, 'Fig1_elastic_net');
fprintf('Fig1 saved. Late gain N %s | F %s\n', mat2str(gain.N, 3), mat2str(gain.F, 3));
for m = 1:2
    M = mks{m};
    for a = 1:3
        fprintf('%s %s late acc SD %s -> EN %s; EN units %d of %d\n', M, S.area{a}, ...
            mat2str(D.(M)(a).lateS, 3), mat2str(D.(M)(a).lateE, 3), D.(M)(a).nUnitsE, D.(M)(a).nCand);
    end
end
close(f);

%% ---- helpers ----
function r = pick_rule(RES, rule, a)
for k = 1:size(RES, 1)
    if strcmp(RES(k, a).R.rule, rule), r = RES(k, a).R; return; end
end
error('rule %s not found', rule);
end

function ON = parse_onsets(file, rule)
txt = fileread(file);
pat = ['(N|F) (V1|V4|IT) ' rule ': t0 thin/medium/thick \[([^\]]*)\] ms \(95% CI \[([^\]]*)\] / \[([^\]]*)\] / \[([^\]]*)\]\); ' ...
       'thin-thick (\S+) ms \[([^,]*), ([^\]]*)\], P_perm = (\S+);'];
tok = regexp(txt, pat, 'tokens');
ON = struct();
for i = 1:numel(tok)
    t = tok{i};
    o.t0 = str2num(t{3}); %#ok<ST2NM>
    o.ci = [str2num(t{4}); str2num(t{5}); str2num(t{6})]; %#ok<ST2NM>
    if size(o.ci, 2) == 1, o.ci = repmat(o.ci, 1, 2); end
    o.d = str2double(t{7});  o.p = str2double(strrep(t{10}, ';', ''));
    ON.(t{1}).(t{2}) = o;
end
end

function s = stars(p)
if ~isfinite(p), s = ''; elseif p <= 0.001, s = '***'; elseif p < 0.01, s = '**'; elseif p < 0.05, s = '*'; else, s = 'n.s.'; end
end
