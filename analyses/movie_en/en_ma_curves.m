function en_ma_curves(maList, outPng)
%EN_MA_CURVES Near- vs far-junction decoder contribution over time for
% several sliding-window lengths, Nilson and Figaro.
%   near: < 4 stimulus widths from the junction; far: > 6 widths.
%   Curves normalised (mean of pre-stimulus frames 0, 300-500 ms frames 1);
%   shaded band = +/- 2 SD of the pre-stimulus frames (frame-to-frame noise).
%   Half-rise times and far-minus-near difference (site bootstrap CI) printed
%   in each panel.

if nargin < 1 || isempty(maList), maList = [2 4 8]; end
nearMax = 4; farMin = 6; nBoot = 300;
rng(20261021, 'twister');
rowsDef = {'N', 'V1'; 'N', 'V4'; 'F', 'V1'; 'F', 'V4'; 'F', 'IT'};
nR = size(rowsDef, 1);
nM = numel(maList);
fig = figure('Color', 'w', 'Position', [40 40 380 * nM 230 * nR], 'Visible', 'off');
cNear = [0.85 0.25 0.10]; cFar = [0.15 0.35 0.65];
for r = 1:nR
    [M, area] = rowsDef{r, :};
    PP = en_paths(M);
    S = load(fullfile(PP.outDir, sprintf('en_timeresolved_%s_bin10_ma8_insample.mat', M)), 'EN');
    EN = S.EN;
    R = EN.(area);
    Q = en_tdq_N(area, M);
    [si, qi] = find(isfinite(Q.along));
    lin = sub2ind(size(Q.along), si, qi);
    along = Q.along(lin);
    td = reshape(Q.td, [], size(Q.td, 3));
    td = td(lin, :);
    ok = all(isfinite(td), 2);
    si = si(ok); along = along(ok); td = td(ok, :);
    grp = zeros(size(si));
    grp(along < nearMax) = 1;
    grp(along > farMin) = 2;
    sites = unique(si);
    binWin = EN.binWin;
    for i = 1:nM
        L = maList(i);
        nF = size(binWin, 1) - L + 1;
        win = [binWin(1:nF, 1), binWin(L:end, 2)];
        tt = mean(win, 2);
        pre = win(:, 2) <= 0;
        late = win(:, 1) >= 300;
        V = slide(R.Braw, L);
        V = V(si, :) .* slide(td, L);
        [yN, yF, tN, tF] = curves(V, ones(size(si)));
        dB = nan(nBoot, 1);
        for b = 1:nBoot
            pick = sites(randi(numel(sites), numel(sites), 1));
            cnt = accumarray(pick, 1, [max(sites) 1]);
            [~, ~, a1, a2] = curves(V, cnt(si));
            dB(b) = a2 - a1;
        end
        ci = prctile(dB, [2.5 97.5]);
        ax = subplot(nR, nM, (r - 1) * nM + i); hold(ax, 'on');
        sdN = std(yN(pre)); sdF = std(yF(pre));
        fill(ax, [tt; flipud(tt)], [2 * sdN * ones(nF, 1); -2 * sdN * ones(nF, 1)], ...
            cNear, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
        fill(ax, [tt; flipud(tt)], [2 * sdF * ones(nF, 1); -2 * sdF * ones(nF, 1)], ...
            cFar, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
        hN = plot(ax, tt, yN, '-', 'Color', cNear, 'LineWidth', 1.4);
        hF = plot(ax, tt, yF, '-', 'Color', cFar, 'LineWidth', 1.4);
        xline(ax, tN, ':', 'Color', cNear); xline(ax, tF, ':', 'Color', cFar);
        yline(ax, 0.5, ':', 'Color', [0.6 0.6 0.6]);
        xlim(ax, [-100 450]); ylim(ax, [-0.6 1.6]);
        set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 8);
        title(ax, sprintf('%s %s, %d-ms window: near %.0f, far %.0f ms, diff %.0f [%.0f %.0f]', ...
            PP.name, area, L * EN.binMs, tN, tF, tF - tN, ci), 'FontSize', 8);
        if i == 1, ylabel(ax, 'Contribution (pre 0, late 1)'); end
        if r == nR, xlabel(ax, 'Time (ms, window centre)'); end
        if r == 1 && i == 1
            legend(ax, [hN hF], {sprintf('near (< %d widths)', nearMax), ...
                sprintf('far (> %d widths)', farMin)}, 'Location', 'northwest', 'Box', 'off');
        end
        fprintf('%s %s L=%2d (%3d ms): near %5.0f far %5.0f diff %5.0f [%5.0f %5.0f] | pre-SD near %.3f far %.3f\n', ...
            M, area, L, L * EN.binMs, tN, tF, tF - tN, ci, sdN, sdF);
    end
end
sgtitle(fig, ['Decoder contribution near vs far from the junction for different sliding windows ' ...
    '(band: \pm2 SD of pre-stimulus frames; dotted: half-rise; [95% CI site bootstrap])'], ...
    'FontSize', 10, 'FontWeight', 'bold');
print(fig, outPng, '-dpng', '-r120');
close(fig);
fprintf('Saved %s\n', outPng);

    function [yN, yF, tN, tF] = curves(V, w)
        cN = (w .* (grp == 1))' * V / sum(w .* (grp == 1));
        cF = (w .* (grp == 2))' * V / sum(w .* (grp == 2));
        yN = ((cN - mean(cN(pre))) / (mean(cN(late)) - mean(cN(pre))))';
        yF = ((cF - mean(cF(pre))) / (mean(cF(late)) - mean(cF(pre))))';
        tN = halfRise(yN, tt);
        tF = halfRise(yF, tt);
    end
end

function M = slide(X, L)
nF = size(X, 2) - L + 1;
M = zeros(size(X, 1), nF);
for f = 1:nF
    M(:, f) = mean(X(:, f:f + L - 1), 2);
end
end

function t = halfRise(y, tt)
% y already normalised: first time after 0 above 0.5 for 3 consecutive frames
t = NaN;
above = y > 0.5;
for k = find(tt(:)' > 0 & above(:)')
    if k + 2 <= numel(y) && all(above(k:k + 2))
        t = tt(k - 1) + (0.5 - y(k - 1)) / (y(k) - y(k - 1)) * (tt(k) - tt(k - 1));
        return;
    end
end
end
