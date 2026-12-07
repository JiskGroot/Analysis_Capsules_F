%% fig4_comp4style.m
% V1 attention on the 9-position animal images (nat_9pos4) in the canonical
% object frame of Pieter's comp4 analysis (PieterRo/Analysis_Capsules,
% analyses/comp4/Plot_Comp4_Crocodile_Occupancy_Aligned_To_Monkey_Cue1.m):
%   - canonical frame = the template object of temp_figs.mat (Cartesian
%     template coordinates, y up), drawn filled grey with its cue 1;
%   - every configuration is aligned to it by the two-point similarity
%     through the cues (fig4_proj_geometry.m: crocodile without reflection,
%     monkey with the generator's reflection, recovered from the images);
%   - unique configurations (array x rotation x position) are the unit: the
%     attend-monkey and attend-crocodile images share one geometry;
%   - the other object is shown as occupancy (% of configurations) outside
%     the canonical object, on Pieter's 0-100% scale.
% In this task cue 1 of both objects is always the shared start cue s, so
% there is one cue set (Pieter's cue-1 case).
% Neural data (added here; not in Pieter's comp4 code): every V1 site with a
% mapped RF (SNR >= SNR_TH) gives one point per configuration, its RF centre
% mapped into the canonical frame, carrying
%   attention = normMUA(canonical object attended) - normMUA(other attended)
% in 10-ms bins (fg 1 = monkey attended, fg 2 = crocodile attended).
% Maps: Gaussian kernel average (s.d. KERNEL_PX screen pixels, converted to
% template units with the median alignment scale), shown where enough
% points contribute. Time courses: per site, mean over its points on the
% canonical object, on the other object (that configuration) and on the
% background; points where the two objects overlap are left out (the
% visible image differs between conditions there); mean +- s.e.m. across
% sites (sites share trials, so the s.e.m. is optimistic).
%
% Inputs (workspace, optional): MONKEYS, CANON ({'monkey','crocodile'}),
%   SNR_TH, KERNEL_PX, MIN_PTS, WINS, OUT_DIR
% Needs: fig4_proj_geometry.m, fig4_proj_cache.m outputs, fig4_proj_rf.m
% Output: results/fig4/comp4style/fig4_comp4style_<canon>_<M>.{png,mat}

if ~exist('MONKEYS', 'var'),   MONKEYS = 'NF'; end
if ~exist('CANON', 'var'),     CANON = {'monkey', 'crocodile'}; end
if ~exist('SNR_TH', 'var'),    SNR_TH = 2; end
if ~exist('KERNEL_PX', 'var'), KERNEL_PX = 12; end
if ~exist('MIN_PTS', 'var'),   MIN_PTS = 15; end
if ~exist('WINS', 'var'),      WINS = [-100 0; 0 100; 100 200; 200 300; 300 400; 400 500]; end
if ~exist('OUT_DIR', 'var'),   OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];
cm = load([B '_code' filesep 'cmap_3d.mat']);
outDir = fullfile(OUT_DIR, 'comp4style');
if ~exist(outDir, 'dir'), mkdir(outDir); end
COL_ATT = [46 184 84] / 255;
COL_DIS = [140 71 184] / 255;
GREY_OBJ = [0.43 0.46 0.47];                % Pieter's canonical-object fill
FS = 6;
CLIM = 0.12;
occMap = interp1(linspace(0, 1, 4), [0.93 0.95 0.94; 0.51 0.72 0.72; 0.14 0.43 0.49; 0.04 0.17 0.22], ...
    linspace(0, 1, 256));                   % Pieter's occupancy colormap
PIX = 2;                                    % raster pixel (template units), as Pieter

for M = MONKEYS
    Gm = load(fullfile(OUT_DIR, sprintf('fig4_proj_geom_%s.mat', M)));
    G = Gm.G; tpl = Gm.tpl;
    D = load(fullfile(OUT_DIR, sprintf('fig4_proj_cache_%s.mat', M)));
    assert(isequal(D.z(:), G.z(:)), 'stimulus order differs between cache and geometry');
    nB = numel(D.tbin);
    rf = fig4_proj_rf(M);
    use = find(D.SNR_day >= SNR_TH & all(isfinite(rf), 2));
    P0 = rf(use, 1) + 1i * rf(use, 2);
    poseM = @(i) struct('a', G.aM(i), 'b', G.bM(i), 'r', G.refl(i));
    poseC = @(i) struct('a', G.aC(i), 'b', G.bC(i), 'r', false);

    key = [G.array, round(G.angle * 100), G.pos];
    [~, ~, gk] = unique(key, 'rows');
    cfgs = [];
    for g = 1:max(gk)
        i1 = find(gk == g & G.fg == 1); i2 = find(gk == g & G.fg == 2);
        if ~isempty(i1) && ~isempty(i2) && D.nTr(i1) > 0 && D.nTr(i2) > 0, cfgs(end + 1, :) = [i1 i2]; end %#ok<SAGROW>
    end
    nCfg = size(cfgs, 1);

    for c = 1:numel(CANON)
        canon = CANON{c};
        if strcmp(canon, 'monkey')
            wCan = tpl.wM; cueCan = tpl.cueM; wOth = tpl.wC; poseCan = poseM; poseOth = poseC;
            colCan = COL_ATT; colOth = COL_DIS; other = 'crocodile'; sgn = 1;      % fg1 - fg2
        else
            wCan = tpl.wC; cueCan = tpl.cueC; wOth = tpl.wM; poseCan = poseC; poseOth = poseM;
            colCan = COL_ATT; colOth = COL_DIS; other = 'monkey'; sgn = -1;        % fg2 - fg1
        end

        % align every configuration to the canonical object
        othAligned = cell(nCfg, 1);
        X = []; Reg = []; Site = []; Att = []; scl = zeros(nCfg, 1);
        for k = 1:nCfg
            i1 = cfgs(k, 1); i2 = cfgs(k, 2);
            pc = poseCan(i1); po = poseOth(i1);
            scl(k) = abs(pc.a);
            othAligned{k} = inv_(fwd(wOth, po), pc);
            w = inv_(P0, pc);
            onCan = inpolygon(real(w), imag(w), real(wCan), imag(wCan));
            onOth = inpolygon(real(w), imag(w), real(othAligned{k}), imag(othAligned{k}));
            reg = zeros(size(w)); reg(onCan & ~onOth) = 1; reg(onOth & ~onCan) = 2; reg(onCan & onOth) = 3;
            a1 = squeeze(double(D.stimMean(use, i1, :))); a2 = squeeze(double(D.stimMean(use, i2, :)));
            X = [X; w]; Reg = [Reg; reg]; Site = [Site; use(:)]; Att = [Att; sgn * (a1 - a2)]; %#ok<AGROW>
        end

        % occupancy of the other object outside the canonical one (Pieter)
        allP = [wCan; vertcat(othAligned{:})];
        margin = 20;
        xv = floor(min(real(allP))) - margin:PIX:ceil(max(real(allP))) + margin;
        yv = floor(min(imag(allP))) - margin:PIX:ceil(max(imag(allP))) + margin;
        nr = numel(yv); nc = numel(xv);
        toRC = @(p) deal((real(p) - xv(1)) / PIX + 1, (imag(p) - yv(1)) / PIX + 1);
        occ = zeros(nr, nc);
        for k = 1:nCfg
            [cc, rr] = toRC(othAligned{k});
            occ = occ + poly2mask(cc, rr, nr, nc);
        end
        [cc, rr] = toRC(wCan);
        canMask = poly2mask(cc, rr, nr, nc);
        occPct = 100 * occ / nCfg;
        occPct(canMask | occ == 0) = NaN;

        % kernel maps per window on the same raster
        sd = KERNEL_PX / median(scl) / PIX;                    % in raster pixels
        h = ceil(3 * sd); kk = exp(-0.5 * ((-h:h) / sd) .^ 2);
        blur = @(A) conv2(conv2(A, kk, 'same'), kk', 'same');
        [cc, rr] = toRC(X);
        ic = round(cc); ir = round(rr);
        inR = ic >= 1 & ic <= nc & ir >= 1 & ir <= nr & Reg ~= 3;
        lin = sub2ind([nr nc], ir(inR), ic(inR));
        cnt = blur(reshape(accumarray(lin, 1, [nr * nc 1]), nr, nc));
        maps = zeros(nr, nc, size(WINS, 1));
        for w = 1:size(WINS, 1)
            inB = D.tbin >= WINS(w, 1) & D.tbin < WINS(w, 2);
            v = mean(Att(:, inB), 2);
            maps(:, :, w) = blur(reshape(accumarray(lin, v(inR), [nr * nc 1]), nr, nc)) ./ max(cnt, eps);
        end

        % per-site time courses by region
        regNames = {canon, other, 'background'}; regCodes = [1 2 0];
        tc = cell(1, 3);
        for r = 1:3
            sel = Reg == regCodes(r);
            [~, ~, si] = unique(Site(sel));
            A = zeros(max([si; 0]), nB);
            for b = 1:nB, A(:, b) = accumarray(si, Att(sel, b), [], @mean); end
            tc{r} = A;
        end
        inW = D.tbin >= 200 & D.tbin <= 500;
        fprintf('\nmonkey %s, canonical %s: %d configurations, %d sites, kernel %.1f template units\n', ...
            M, canon, nCfg, numel(use), sd * PIX);
        fprintf('  max occupancy of the %s outside the %s: %.1f%%\n', other, canon, max(occPct(:), [], 'omitnan'));
        for r = 1:3
            x = mean(tc{r}(:, inW), 2);
            fprintf('  RF on %-10s %3d sites: %s attended - %s attended, 200-500 ms %+.3f +- %.3f\n', ...
                regNames{r}, numel(x), canon, other, mean(x), std(x) / sqrt(numel(x)));
        end

        %% figure
        nW = size(WINS, 1);
        W = 18.3; ar = nr / nc;
        occW = 5.2; occH = occW * ar;
        frW = (W - occW - 1.6) / 3; frH = frW * ar;
        H = max(occH, 2 * frH + 0.5) + 5.2;
        fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 1 W H], ...
            'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial', 'DefaultAxesFontSize', FS, ...
            'DefaultTextFontSize', FS, 'DefaultAxesLineWidth', 0.5, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
        yTop = H - 0.6;

        % occupancy (Pieter)
        ax = axes(fig, 'Units', 'centimeters', 'Position', [0.3, yTop - occH, occW, occH]); hold(ax, 'on');
        hI = imagesc(ax, xv, yv, occPct);
        set(hI, 'AlphaData', 0.92 * double(~isnan(occPct)));
        colormap(ax, occMap); clim(ax, [0 100]);
        fill(ax, real(wCan), imag(wCan), GREY_OBJ, 'EdgeColor', [0.16 0.18 0.18], 'LineWidth', 0.8);
        plot(ax, real(cueCan(1)), imag(cueCan(1)), 'o', 'MarkerSize', 4, 'MarkerFaceColor', [0.10 0.45 0.82], ...
            'MarkerEdgeColor', 'w');
        set(ax, 'YDir', 'normal', 'DataAspectRatio', [1 1 1], 'XLim', xv([1 end]), 'YLim', yv([1 end]), 'Visible', 'off');
        text(ax, 0, 1.02, sprintf('%s occupancy, aligned to the %s (n = %d configurations)', ...
            capital(other), canon, nCfg), 'Units', 'normalized', 'VerticalAlignment', 'bottom', 'Visible', 'on');
        cb = colorbar(ax, 'southoutside'); cb.Units = 'centimeters';
        cb.Position = [0.8, yTop - occH - 0.55, occW - 1, 0.12]; cb.FontSize = 5; cb.TickDirection = 'out';
        cb.Label.String = sprintf('%s occupancy (%% of configurations)', capital(other)); cb.Label.FontSize = 5;

        % attention frames
        for w = 1:nW
            col = mod(w - 1, 3); row = floor((w - 1) / 3);
            ax = axes(fig, 'Units', 'centimeters', 'Position', ...
                [occW + 0.9 + col * frW, yTop - frH - row * (frH + 0.45), frW - 0.1, frH]); hold(ax, 'on');
            imagesc(ax, xv, yv, maps(:, :, w), 'AlphaData', 0.95 * min(1, cnt / MIN_PTS));
            colormap(ax, cm.cmap_3d); clim(ax, [-CLIM CLIM]);
            plot(ax, real([wCan; wCan(1)]), imag([wCan; wCan(1)]), 'Color', [.2 .2 .2], 'LineWidth', 0.6);
            contour(ax, xv, yv, occ / nCfg * 100, [50 50], '--', 'Color', colOth * 0.8, 'LineWidth', 0.5);
            set(ax, 'YDir', 'normal', 'DataAspectRatio', [1 1 1], 'XLim', xv([1 end]), 'YLim', yv([1 end]), ...
                'Visible', 'off');
            text(ax, 0.5, 1.02, sprintf('%d to %d ms', WINS(w, :)), 'Units', 'normalized', ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Visible', 'on');
        end
        cb = colorbar(ax, 'eastoutside'); cb.Units = 'centimeters';
        cb.Position = [W - 0.55, yTop - 2 * frH - 0.45, 0.12, 2 * frH + 0.45]; cb.FontSize = 5; cb.TickDirection = 'out';
        cb.Ticks = [-0.1 0 0.1];
        cb.Label.String = sprintf('%s attended - %s attended', capital(canon), other); cb.Label.FontSize = 5;

        % time courses
        ax = axes(fig, 'Units', 'centimeters', 'Position', [1.3 0.85 7 3.2]); hold(ax, 'on');
        cols = {colCan, colOth, [.5 .5 .5]};
        for r = 1:3
            A = tc{r};
            mu = mean(A, 1); se = std(A, 0, 1) / sqrt(size(A, 1));
            fill(ax, [D.tbin fliplr(D.tbin)], [mu + se fliplr(mu - se)], cols{r}, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
            hL(r) = plot(ax, D.tbin, mu, 'Color', cols{r}, 'LineWidth', 1); %#ok<SAGROW>
            lbl{r} = sprintf('RF on %s (%d sites)', regNames{r}, size(A, 1)); %#ok<SAGROW>
        end
        yline(ax, 0, 'Color', [.7 .7 .7]); xline(ax, 0, ':');
        set(ax, 'XLim', [-100 500]);
        xlabel(ax, 'Time (ms)'); ylabel(ax, sprintf('%s - %s attended', capital(canon), other));
        legend(ax, hL, lbl, 'Box', 'off', 'Location', 'northwest', 'FontSize', 5);
        text(ax, 1.05, 1, sprintf(['Monkey %s, V1, %d sites (SNR >= %g)\n%d configurations x 2 attention ' ...
            'conditions\nkernel s.d. %d screen px\ndashed: %s in >= 50%% of configurations'], ...
            M, numel(use), SNR_TH, nCfg, KERNEL_PX, other), 'Units', 'normalized', 'VerticalAlignment', 'top', ...
            'FontSize', 5, 'Color', [.3 .3 .3]);
        set(fig, 'Renderer', 'painters');
        tag = sprintf('fig4_comp4style_%s_%s', canon, M);
        exportgraphics(fig, fullfile(outDir, [tag '.png']), 'Resolution', 250);
        save(fullfile(outDir, [tag '.mat']), 'occPct', 'occ', 'xv', 'yv', 'maps', 'cnt', 'tc', 'regNames', ...
            'othAligned', 'cfgs', 'use', 'SNR_TH', 'KERNEL_PX', 'WINS', 'canon');
        close(fig);
        fprintf('  saved %s.png\n', tag);
    end
end

function p = fwd(w, ps)
if ps.r, w = conj(w); end
p = ps.a * w + ps.b;
end

function w = inv_(p, ps)
w = (p - ps.b) / ps.a;
if ps.r, w = conj(w); end
end

function s = capital(s)
s(1) = upper(s(1));
end
