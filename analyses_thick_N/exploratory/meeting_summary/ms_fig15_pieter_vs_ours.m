%% ms_fig15_pieter_vs_ours.m
% Elastic-net decoder on thick2 with our normalisation (per-trial baseline + day
% centring) vs Pieter's (site (normMUA - spontaneous) / (top - spontaneous), no trial
% baseline, no day centring). Everything else identical (margin RF rule, same folds,
% hyperparameter CV, one-SE rule, held-out read-out). Reads en_nature_cache_<M>.mat and
% en_nature_cache_<M>_pieter.mat (en_nature_compute.m with NORM = 'trial' / 'pieter').
S = ms_style();
RULE = 'margin';  mons = {'N', 'F'};  areas = {'V1', 'V4', 'IT'};
cO = [0.10 0.35 0.65];  cP = [0.85 0.40 0.10];
f = figure('Units', 'centimeters', 'Position', [2 2 32 17], 'Color', 'w', 'Visible', 'off');
lines_ = {};
for m = 1:2
    M = mons{m};
    if M == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
    d = fullfile(cfg.resultsDir, 'elastic_net_decoder');
    A0 = load(fullfile(d, sprintf('en_nature_cache_%s.mat', M)));  A1 = load(fullfile(d, sprintf('en_nature_cache_%s_pieter.mat', M)));
    N0 = A0.NAT.(RULE);  N1 = A1.NAT.(RULE);
    y0 = 0.53 - (m - 1) * 0.44;  hh = 0.32;

    % accuracy time courses (mean over widths)
    for ai = 1:3
        ax = ms_axes(f, [0.06 + (ai - 1) * 0.12, y0, 0.10, hh], S);
        a0 = N0.(areas{ai});  a1 = N1.(areas{ai});
        plot(ax, [-100 500], [0.5 0.5], '-', 'Color', S.light);
        plot(ax, A0.NAT.tC, movmean(mean(a0.acc, 2), 3), '-', 'Color', cO, 'LineWidth', 1.6);
        plot(ax, A1.NAT.tC, movmean(mean(a1.acc, 2), 3), '-', 'Color', cP, 'LineWidth', 1.6);
        xlim(ax, [-100 500]);  ylim(ax, [0.4 0.8]);  set(ax, 'XTick', 0:200:400);
        title(ax, areas{ai}, 'FontSize', 10, 'FontWeight', 'bold');
        if ai == 1
            ylabel(ax, 'Decoding accuracy');
            text(ax, -400, 0.6, sprintf('Monkey %s', M), 'Rotation', 90, 'FontName', S.font, 'FontSize', 11, ...
                'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'Color', S.mk.(M));
        else
            set(ax, 'YTickLabel', []);
        end
        if m == 2, xlabel(ax, 'Time (ms)'); end
        if m == 1 && ai == 1
            text(ax, -90, 0.79, 'ours', 'Color', cO, 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
            text(ax, -90, 0.75, 'Pieter''s norm.', 'Color', cP, 'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', 8.5);
        end
        text(ax, 490, 0.41, sprintf('%d / %d units', a0.nNonzero, a1.nNonzero), 'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'bottom', 'FontName', S.font, 'FontSize', 7, 'Color', S.grey);
    end
    if m == 1, ms_letter(f, ax, 'a', S, 0.29); end

    % window accuracy (Pieter's number) per width
    ax = ms_axes(f, [0.45 y0 0.15 hh], S);
    off = [-0.25 0 0.25];
    for ai = 1:3
        w0 = N0.(areas{ai}).windowAcc;  w1 = N1.(areas{ai}).windowAcc;
        for t = 1:3
            x = ai + off(t);
            plot(ax, [x x] - 0.04, [0.5 w0(t)], '-', 'Color', S.tier(t, :), 'LineWidth', 3);
            plot(ax, [x x] + 0.04, [0.5 w1(t)], '-', 'Color', S.tier(t, :), 'LineWidth', 3);
            plot(ax, x - 0.04, w0(t), 'o', 'MarkerSize', 4, 'MarkerFaceColor', cO, 'MarkerEdgeColor', 'none');
            plot(ax, x + 0.04, w1(t), 'o', 'MarkerSize', 4, 'MarkerFaceColor', cP, 'MarkerEdgeColor', 'none');
        end
        lines_{end + 1} = sprintf('%s %s window acc ours %s | Pieter %s; units %d / %d of %d / %d', M, areas{ai}, ...
            mat2str(w0, 3), mat2str(w1, 3), N0.(areas{ai}).nNonzero, N1.(areas{ai}).nNonzero, N0.(areas{ai}).nUnits, N1.(areas{ai}).nUnits); %#ok<SAGROW>
    end
    xlim(ax, [0.5 3.5]);  ylim(ax, [0.5 0.92]);  set(ax, 'XTick', 1:3, 'XTickLabel', areas);
    ylabel(ax, 'Window accuracy 300-500 ms');
    if m == 1, title(ax, {'Pieter''s accuracy measure', '(thin / medium / thick)'}, 'FontSize', 9, 'FontWeight', 'normal'); end
    if m == 1, ms_letter(f, ax, 'b', S, 0.05); end

    % onsets per width
    ax = ms_axes(f, [0.66 y0 0.15 hh], S);
    for ai = 1:3
        for k = 1:2
            if k == 1, a = N0.(areas{ai}); col = cO; dx = -0.08; else, a = N1.(areas{ai}); col = cP; dx = 0.08; end
            F = a.fit.shared;  t0 = F.t0;  t0(~a.decodable) = NaN;  ci = F.ci;
            xs = ai + off + dx;
            for t = 1:3
                if isfinite(t0(t)), plot(ax, [xs(t) xs(t)], ci(:, t), '-', 'Color', col, 'LineWidth', 0.8); end
            end
            plot(ax, xs, t0, '-o', 'Color', col, 'LineWidth', 0.8, 'MarkerSize', 4, 'MarkerFaceColor', col, 'MarkerEdgeColor', 'w');
        end
    end
    xlim(ax, [0.5 3.5]);  ylim(ax, [100 420]);  set(ax, 'XTick', 1:3, 'XTickLabel', areas);
    ylabel(ax, 'Onset t_0 (ms), thin / medium / thick');
    if m == 1, title(ax, 'Attention onset per width', 'FontSize', 9, 'FontWeight', 'normal'); ms_letter(f, ax, 'c', S, 0.05); end

    % thin - thick
    ax = ms_axes(f, [0.86 y0 0.12 hh], S);
    plot(ax, [0 0], [0.5 3.5], '-', 'Color', S.light);
    for ai = 1:3
        for k = 1:2
            if k == 1, a = N0.(areas{ai}); col = cO; dy = -0.12; else, a = N1.(areas{ai}); col = cP; dy = 0.12; end
            F = a.fit.shared;
            ok = all(a.decodable([1 3])) && isfinite(F.diff(1));
            y = ai + dy;
            if ok
                plot(ax, F.diffCI(:, 1), [y y], '-', 'Color', col, 'LineWidth', 1);
                plot(ax, F.diff(1), y, 'o', 'MarkerSize', 5, 'MarkerFaceColor', col, 'MarkerEdgeColor', 'w');
                text(ax, 205, y, pstr(F.pPerm(1)), 'FontName', S.font, 'FontSize', 7, 'Color', col, 'HorizontalAlignment', 'right');
                lines_{end + 1} = sprintf('%s %s %s: t0 %s, thin-thick %+.0f [%.0f %.0f] P %.3f', M, areas{ai}, ...
                    ternary(k == 1, 'ours  ', 'pieter'), mat2str(round(F.t0)), F.diff(1), F.diffCI(1, 1), F.diffCI(2, 1), F.pPerm(1)); %#ok<SAGROW>
            else
                if a.decodable(1), lab = 'thin: no fit'; else, lab = 'thin n.d.'; end
                text(ax, 0, y, lab, 'FontName', S.font, 'FontSize', 7, 'Color', col);
                lines_{end + 1} = sprintf('%s %s %s: %s', M, areas{ai}, ternary(k == 1, 'ours  ', 'pieter'), lab); %#ok<SAGROW>
            end
        end
    end
    set(ax, 'YDir', 'reverse', 'YTick', 1:3, 'YTickLabel', areas);  xlim(ax, [-50 210]);  ylim(ax, [0.5 3.5]);
    xlabel(ax, 'Thin - thick t_0 (ms)');
    if m == 1, title(ax, 'Width effect', 'FontSize', 9, 'FontWeight', 'normal'); ms_letter(f, ax, 'd', S, 0.04); end
end
ms_header(f, S, 'Elastic-net decoder with Pieter''s normalisation vs ours (thick2, margin RF rule)', ...
    ['Ours: per-trial pre-stimulus baseline + recording-day centring. Pieter''s: (normMUA - spontaneous) / (top response - spontaneous) per site, ' ...
     'no trial baseline, no day centring. Both: same units, folds, CV-tuned alpha/lambda (one-SE rule), held-out read-out.']);
annotation(f, 'textbox', [0.02 0.0 0.96 0.035], 'String', ...
    ['a: per-10-ms-bin accuracy of the late-window decoder, mean over widths, 30-ms smoothing; numbers = units with nonzero weight (ours / Pieter''s). ' ...
     'b: accuracy of the 300-500 ms window score (Pieter''s measure). c, d: logistic t_0 with 95% image-bootstrap CI; P = image-label permutation.'], ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
ms_save(f, S, 'Fig15_pieter_norm_vs_ours');
close(f);
fprintf('%s\n', lines_{:});

function s = pstr(p)
if ~isfinite(p), s = ''; elseif p <= 0.001, s = 'P\leq.001'; else, s = strrep(sprintf('P=%.3f', p), '0.', '.'); end
end
function o = ternary(c, a, b), if c, o = a; else, o = b; end, end
