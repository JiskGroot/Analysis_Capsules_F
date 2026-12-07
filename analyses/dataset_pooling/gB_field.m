%% gB_field.m
% Attentional modulation over the whole field, in the frame of the TARGET
% animal (pool B by default, V1, monkeys N and F).
% For every V1 site (SNR >= 2) and every layout, the true RF centre is put
% in the template coordinates of animal X (crocodile, then monkey), and
%   m = response(X is the target) - response(the other animal is the target)
% (same layout, same site, mean 200-500 ms). Regions per observation:
%   target      RF centre on X only
%   distractor  RF centre on the other animal only
%   bg next to target  on neither, within NEAR_DEG of X's outline and closer to X
%   bg next to other   on neither, within NEAR_DEG of the other's outline and closer to it
%   bg far             on neither, further than NEAR_DEG from both (no natural sign:
%                      the same RFs enter the other frame with opposite sign)
% Observations whose RF disc reaches the overlap of the two animals are left
% out (the animal on top, and so the image, changes with the target).
% The other animal lies in a different place in every layout: its outline
% is drawn where it lies in >= 50% of layouts (dashed), and as shading.
% Summary per region: site means (each site averaged over its layouts),
% 95% CI over sites (sites share trials, so this is optimistic).
% Output: results/dataset_pooling/gB_simple/b5_field_<M>.png, field_<M>.mat
%
% Inputs (workspace, optional): GROUP ('B'), MONKEYS, NEAR_DEG

if ~exist('GROUP', 'var'), GROUP = 'B'; end
if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('NEAR_DEG', 'var'), NEAR_DEG = 1; end
OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
FIG = fullfile(OUT, sprintf('g%s_simple', GROUP)); if ~isfolder(FIG), mkdir(FIG); end
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
cm = load([B '_code' filesep 'cmap_3d.mat']);
if GROUP == 'B'
    SETS = {'nat_9pos4', 'back_grid4', 'back_grid_half_NEW1'};
    TRUEK = containers.Map(SETS, {0.85, 0.85, 0.85 * 25.62 / 22.85});
    PPD = containers.Map(SETS, {22.85, 22.85, 25.62});
else
    SETS = {'comp4', 'comp_nat', 'comp_text', 'comp_back100', 'comp_half'};
    TRUEK = struct('N', containers.Map(SETS, {0.75, 0.75, 0.75, 0.75, 0.75 * 28.93 / 25.86}), ...
                   'F', containers.Map(SETS, {0.85, 0.85, 0.85, 0.85, 0.85}));
    PPD = containers.Map(SETS, {25.86, 25.86, 25.86, 25.86, 28.93});
end
TRUESY = struct('N', 1, 'F', -1);
OBJ = {'crocodile', 'monkey'};
REG = {'target', 'other animal', 'surround of target', 'surround of other'};
COLR = [46 184 84; 140 71 184; 120 170 130; 175 140 200; 190 190 190] / 255;
SNR_TH = 2; KERNEL = 18; MIN_W = 6; CLIM = 0.10; PIX = 3;
[gx, gy] = meshgrid(linspace(-1, 1, 7)); DISC = gx(gx .^ 2 + gy .^ 2 <= 1) + 1i * gy(gx .^ 2 + gy .^ 2 <= 1);
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');

for M = MONKEYS
    Ob = struct('X', [], 'w', [], 'm', [], 'reg', [], 'ch', [], 'ds', [], 'dX', [], 'dY', [], 'bg', [], 'rdeg', []);
    TCo = [];
    OCC = {[], []}; nLay = [0 0];
    for k = 1:numel(SETS)
        fR = fullfile(OUT, sprintf('resp_%s_%s.mat', M, SETS{k}));
        if ~isfile(fR), continue; end
        C = load(fullfile(OUT, sprintf('cov_%s_%s.mat', M, SETS{k})), 'site', 'info');
        R = load(fR);
        TPL = C.info.TPL;
        if isstruct(TRUEK), kT = TRUEK.(M)(SETS{k}); else, kT = TRUEK(SETS{k}); end
        site = C.site; raw = site.c / C.info.k; rr = site.r / C.info.k;
        site.c = kT * (real(raw) + 1i * TRUESY.(M) * imag(raw)); site.r = kT * rr;
        site = site(R.SNR_day(site.ch) >= SNR_TH & isfinite(site.c), :);
        nearPx = NEAR_DEG * PPD(SETS{k});
        st = R.stim; nS = height(st);
        Avg = spdiags(1 ./ st.nTr, 0, nS, nS) * sparse(R.trialStim, 1:numel(R.trialStim), 1, nS, numel(R.trialStim));
        late = double(R.Wlate) * Avg';
        key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
        i2 = find(st.fg == 2); i1all = find(st.fg == 1);
        [ff, loc] = ismember(key(i2, :), key(i1all, :), 'rows');
        pairs = [i2(ff), i1all(loc(ff))];
        c = site.c;
        Dp = c + site.r .* DISC.';                                  % RF discs, screen
        for j = 1:size(pairs, 1)
            g2 = pairs(j, 1); g1 = pairs(j, 2);
            cP = st.cls(g2); cS = 3 - cP;
            pP = st.aP(g2) * TPL(cP).w + st.bP(g2);
            if st.refl(g2), pS = st.aS(g2) * conj(TPL(cS).w) + st.bS(g2); else, pS = st.aS(g2) * TPL(cS).w + st.bS(g2); end
            onP = inpolygon(real(c), imag(c), real(pP), imag(pP));
            onS = inpolygon(real(c), imag(c), real(pS), imag(pS));
            dP = reshape(inpolygon(real(Dp(:)), imag(Dp(:)), real(pP), imag(pP)), size(Dp));
            dS = reshape(inpolygon(real(Dp(:)), imag(Dp(:)), real(pS), imag(pS)), size(Dp));
            keep = ~any(dP & dS, 2);                               % RF does not reach the overlap
            dPo = min(abs(c - pP(1:3:end).'), [], 2); dSo = min(abs(c - pS(1:3:end).'), [], 2);
            mPS = late(site.ch, g2) - late(site.ch, g1);           % P target - S target
            tPS = reshape(double(R.stimMean(site.ch, g2, :) - R.stimMean(site.ch, g1, :)), height(site), []);
            for X = 1:2                                            % frame of animal X
                if cP == X
                    w = (c - st.bP(g2)) / st.aP(g2); sg = 1; onX = onP; onY = onS; dX = dPo; dY = dSo;
                    oth = (pS - st.bP(g2)) / st.aP(g2);
                else
                    w = (c - st.bS(g2)) / st.aS(g2); if st.refl(g2), w = conj(w); end
                    sg = -1; onX = onS; onY = onP; dX = dSo; dY = dPo;
                    oth = (pP - st.bS(g2)) / st.aS(g2); if st.refl(g2), oth = conj(oth); end
                end
                if cP == X, tX = any(dP, 2); tY = any(dS, 2); else, tX = any(dS, 2); tY = any(dP, 2); end
                % 1 target, 2 other animal, 3 surround of target (RF clear of both animals,
                % nearer the target, centre within NEAR_DEG), 4 surround of the other, 5 rest of background
                reg = 5 * ones(size(c));
                clear_ = ~tX & ~tY;
                reg(clear_ & dX < nearPx & dX <= dY) = 3; reg(clear_ & dY < nearPx & dY < dX) = 4;
                reg(onX & ~onY) = 1; reg(onY & ~onX) = 2; reg(onX & onY) = 0;
                s = keep & reg > 0;
                n = sum(s);
                Ob.X = [Ob.X; X * ones(n, 1)]; Ob.w = [Ob.w; w(s)]; Ob.m = [Ob.m; sg * mPS(s)];
                Ob.reg = [Ob.reg; reg(s)]; Ob.ch = [Ob.ch; site.ch(s)]; Ob.ds = [Ob.ds; k * ones(n, 1)];
                ppd = PPD(SETS{k});
                Ob.dX = [Ob.dX; dX(s) / ppd]; Ob.dY = [Ob.dY; dY(s) / ppd]; Ob.bg = [Ob.bg; ~onX(s) & ~onY(s)];
                Ob.rdeg = [Ob.rdeg; site.r(s) / ppd];
                TCo = [TCo; sg * tPS(s, :)]; %#ok<AGROW>
                OCC{X}{end + 1} = oth; nLay(X) = nLay(X) + 1;
            end
        end
        tbin = double(R.tbin);
        fprintf('%s %-20s %3d sites, %3d layouts\n', M, SETS{k}, height(site), size(pairs, 1));
    end

    %% summaries per region, both target animals together (site means, 95% CI over sites)
    V = nan(1, 4); CI = nan(4, 2); NS = zeros(1, 4); TCR = nan(4, numel(tbin));
    for r = 1:4
        s = Ob.reg == r;
        [~, ~, si] = unique(Ob.ch(s));
        v = accumarray(si, Ob.m(s), [], @mean);
        V(r) = mean(v); NS(r) = numel(v); CI(r, :) = prctile(bootstrp(1000, @mean, v), [2.5 97.5]);
        T_ = TCo(s, :); tc = zeros(numel(v), numel(tbin));
        for b = 1:numel(tbin), tc(:, b) = accumarray(si, T_(:, b), [], @mean); end
        TCR(r, :) = mean(tc, 1);
    end
    % background: modulation vs distance of the RF centre from the nearer animal's outline
    DB = [0 0.25 0.5 0.75 1 1.5 2 3];
    PRO = nan(2, numel(DB) - 1); PCI = nan(2, numel(DB) - 1, 2);
    for side = 1:2                                    % 1 nearer the target, 2 nearer the other animal
        if side == 1, sel = Ob.bg & Ob.dX <= Ob.dY; d = Ob.dX; else, sel = Ob.bg & Ob.dY < Ob.dX; d = Ob.dY; end
        for q = 1:numel(DB) - 1
            s = sel & d >= DB(q) & d < DB(q + 1);
            if sum(s) < 30, continue; end
            [~, ~, si] = unique(Ob.ch(s)); v = accumarray(si, Ob.m(s), [], @mean);
            PRO(side, q) = mean(v); PCI(side, q, :) = prctile(bootstrp(500, @mean, v), [2.5 97.5]);
        end
    end
    rRF = median(Ob.rdeg);
    fprintf('monkey %s, 200-500 ms, target - other animal target (site means [95%% CI over sites]):\n', M);
    for r = 1:4, fprintf('  %-26s %+.3f [%+.3f %+.3f]  %d sites\n', REG{r}, V(r), CI(r, :), NS(r)); end
    fprintf('  background vs distance (deg) %s, RF radius %.2f deg\n', mat2str(DB), rRF);
    fprintf('    nearer target: %s\n    nearer other:  %s\n', mat2str(round(PRO(1, :), 3)), mat2str(round(PRO(2, :), 3)));

    %% figure: maps (top), region bars + time courses (bottom)
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 18 16.6], 'Visible', 'off');
    for X = 1:2
        T = TPL(X).w;
        bx = [min(real(T)) max(real(T))]; by = [min(imag(T)) max(imag(T))];
        wd = diff(bx); ht = diff(by);
        xv = (bx(1) - 0.55 * wd):PIX:(bx(2) + 0.55 * wd);
        yv = (by(1) - 0.9 * wd / 2):PIX:(by(2) + 0.9 * wd / 2);
        [XX, YY] = meshgrid(xv, yv);
        % occupancy of the other animal
        occ = zeros(size(XX));
        for q = 1:numel(OCC{X})
            o = OCC{X}{q};
            occ = occ + poly2mask((real(o) - xv(1)) / PIX + 1, (imag(o) - yv(1)) / PIX + 1, numel(yv), numel(xv));
        end
        occ = occ / numel(OCC{X});
        % kernel map of all observations in this frame
        s = Ob.X == X;
        ci = round((real(Ob.w(s)) - xv(1)) / PIX) + 1; ri = round((imag(Ob.w(s)) - yv(1)) / PIX) + 1;
        ok = ci >= 1 & ci <= numel(xv) & ri >= 1 & ri <= numel(yv);
        mv = Ob.m(s);
        A = accumarray([ri(ok) ci(ok)], mv(ok), size(XX)); Nn = accumarray([ri(ok) ci(ok)], 1, size(XX));
        h = ceil(3 * KERNEL / PIX); kk = exp(-0.5 * ((-h:h) * PIX / KERNEL) .^ 2);
        bl = @(Z) conv2(conv2(Z, kk, 'same'), kk', 'same');
        Wt = bl(Nn); Mp = bl(A) ./ max(Wt, eps);
        rgb = ind2rgb(round(rescale(Mp, 1, size(cm.cmap_3d, 1), 'InputMin', -CLIM, 'InputMax', CLIM)), cm.cmap_3d);
        ax = axes(fig, 'Units', 'centimeters', 'Position', [0.4, 16.6 - X * 5.65, 12.4, 4.9]); hold(ax, 'on');
        image(ax, xv, yv, rgb, 'AlphaData', min(1, Wt / MIN_W));
        contour(ax, xv, yv, occ, [0.2 0.2], '--', 'Color', [0.45 0.25 0.6], 'LineWidth', 1);
        plot(ax, real(T([1:end 1])), imag(T([1:end 1])), 'k', 'LineWidth', 1.2);
        set(ax, 'YDir', 'normal', 'DataAspectRatio', [1 1 1], 'XLim', xv([1 end]), 'YLim', yv([1 end]), 'Visible', 'off');
        colormap(ax, cm.cmap_3d); clim(ax, [-CLIM CLIM]);
        text(ax, 0, 1, sprintf('Target = %s (black); dashed: the %s in >= 20%% of layouts', ...
            OBJ{X}, OBJ{3 - X}), 'Units', 'normalized', 'VerticalAlignment', 'bottom', 'FontSize', 7.5);
        if X == 1
            cb = colorbar(ax, 'eastoutside'); cb.Units = 'centimeters'; cb.Position = [13.3 5.4 0.25 10.3];
            cb.Label.String = 'target - other animal target (200-500 ms)'; cb.FontSize = 7;
        end
    end
    % region bars (both target animals together)
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.3, 1.3, 4.2, 3.4]); hold(ax, 'on');
    ORD = [1 3 2];                                   % target, surround of target, other animal
    LB = {'on target', 'next to target', 'on other animal'};
    for q = 1:3
        r = ORD(q);
        bar(ax, q, V(r), 0.7, 'FaceColor', COLR(r, :), 'EdgeColor', 'none');
        errorbar(ax, q, V(r), V(r) - CI(r, 1), CI(r, 2) - V(r), 'k', 'LineWidth', 0.8, 'CapSize', 3);
    end
    yline(ax, 0, 'Color', [.5 .5 .5]);
    set(ax, 'XTick', 1:3, 'XTickLabel', LB, 'FontSize', 7, 'TickDir', 'out', 'Box', 'off', 'YLim', [-0.08 0.08]);
    xtickangle(ax, 25); ylabel(ax, 'Modulation 200-500 ms');
    title(ax, 'Where the RF is', 'FontWeight', 'normal', 'FontSize', 7.5);
    % background vs distance from the target outline
    ax = axes(fig, 'Units', 'centimeters', 'Position', [7.0, 1.3, 4.6, 3.4]); hold(ax, 'on');
    xc = (DB(1:end - 1) + DB(2:end)) / 2;
    errorbar(ax, xc, PRO(1, :), PRO(1, :) - PCI(1, :, 1), PCI(1, :, 2) - PRO(1, :), 'o-', 'Color', COLR(3, :) * 0.8, ...
        'MarkerFaceColor', COLR(3, :) * 0.8, 'MarkerSize', 3.5, 'LineWidth', 1.1, 'CapSize', 2);
    yline(ax, 0, 'Color', [.5 .5 .5]); xline(ax, rRF, ':', 'Color', [.4 .4 .4]);
    set(ax, 'XLim', [0 3], 'YLim', [-0.02 0.06], 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
    xlabel(ax, 'Distance from the target outline (deg)');
    title(ax, 'Background beside the target', 'FontWeight', 'normal', 'FontSize', 7.5);
    text(ax, rRF + 0.05, 0.055, 'RF radius', 'FontSize', 6.5, 'Color', [.4 .4 .4]);
    % time courses
    ax = axes(fig, 'Units', 'centimeters', 'Position', [12.6 1.3 5.1 3.4]); hold(ax, 'on');
    for q = 1:3, plot(ax, tbin, TCR(ORD(q), :), 'Color', COLR(ORD(q), :), 'LineWidth', 1.4); end
    yline(ax, 0, 'Color', [.5 .5 .5]); xline(ax, 0, ':');
    set(ax, 'XLim', [-100 500], 'FontSize', 7, 'TickDir', 'out', 'Box', 'off');
    xlabel(ax, 'Time (ms)'); title(ax, 'Time course', 'FontWeight', 'normal', 'FontSize', 7.5);
    legend(ax, LB, 'Location', 'northwest', 'Box', 'off', 'FontSize', 6.5);
    exportgraphics(fig, fullfile(FIG, sprintf('b5_field_%s.png', M)), 'Resolution', 220); close(fig);
    save(fullfile(FIG, sprintf('field_%s.mat', M)), 'V', 'CI', 'NS', 'TCR', 'tbin', 'REG', 'OBJ', 'NEAR_DEG', 'PRO', 'PCI', 'DB', 'rRF');
end
