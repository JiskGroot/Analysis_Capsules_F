%% sameobj_traces.m
% Time course of the attentional effect in the same-object pools
% (sameobj_pool.m): activity traces and lines-style movies.
%
% Observations and site selection as in sameobj_pool.m (cache/obs_<M>_<ds>.mat):
% one site x one picture whose RF lies on one animal (V1/V4 strict rule, IT
% dominant rule). Per observation, in 10-ms bins (-100..500 ms, normMUA):
%   target     = response with the animal in the RF as the target
%   distractor = same site, same picture, the other animal as the target
% Site trace = mean over its observations (all datasets of the pool); curve
% = mean over sites, band = s.e.m. over sites. N+F = mean of the monkeys
% (s.e. = sqrt(seN^2 + seF^2) / 2). No neutral condition exists in these
% sets, so target vs distractor cannot be split into enhancement and
% suppression relative to a baseline; the traces show both conditions.
% comp_back100 / comp_half: city trials only (sameobj_tc_cache.m).
%
% Outputs (results/dataset_pooling/sameobj/):
%   sameobj_traces_<pool>_<SEL>.png/.pdf   rows V1/V4/IT (activity + target - distractor), cols N, F, N+F
%   sameobj_frames_<pool>_<SEL>_<MK>.png   50-ms map frames (rows area x animal)
%   sameobj_movie_<pool>_<SEL>_<MK>.mp4    one frame per 10-ms bin, 30-ms window, 10 fps
%
% Inputs (workspace, optional): POOLS_RUN, SEL ('day5' | 'lines' | 'lines2'),
%   MOVIE_MK (cell of 'N' 'F' 'NF'), WIN_MS, MAKE_MOVIE, WRITE_TRACES,
%   KMODE / KFRAC (map kernel, sameobj_rf_kernel.m; default half the RF size, frames
%   and movies get the suffix _rfk50)

if ~exist('POOLS_RUN', 'var'), POOLS_RUN = {'grey', 'city'}; end
if ~exist('SEL', 'var'), SEL = 'day5'; end
if ~exist('MOVIE_MK', 'var'), MOVIE_MK = {'NF', 'N', 'F'}; end
if ~exist('WIN_MS', 'var'), WIN_MS = 30; end
if ~exist('MAKE_MOVIE', 'var'), MAKE_MOVIE = true; end
if ~exist('WRITE_TRACES', 'var'), WRITE_TRACES = true; end
if ~exist('KMODE', 'var'), KMODE = 'rf'; end      % 'rf' = one s.d. per area from the RF sizes (sameobj_rf_kernel.m) | 'fixed' = KERNEL template units
if ~exist('KFRAC', 'var'), KFRAC = 0.5; end       % kernel s.d. = KFRAC x RF-size s.d. (KMODE 'rf'); suffix _rfk (1) or _rfk<100*KFRAC>
SNR_TH = struct('N', 0.7, 'F', 0.5);
AREAS = {'V1', 'V4', 'IT'}; KERNEL = [15 15 25]; MIN_W = 8; PIX = 2;
SLAB = struct('day5', 'SNR_{day} \geq 5', 'lines', 'SNR lines (N>0.7, F>0.5)', 'lines2', 'SNR lines + SNR_{day} \geq 2');
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
FIG = fullfile(OUT, 'sameobj'); CACHE = fullfile(FIG, 'cache');
if strcmp(KMODE, 'rf')
    RFK = sameobj_rf_kernel(CACHE); KERNEL = KFRAC * RFK.sdTpl;   % template units (same in every pool)
    KSFX = '_rfk'; if KFRAC ~= 1, KSFX = sprintf('_rfk%.0f', 100 * KFRAC); end
else, KSFX = '';
end
fprintf('map kernel s.d. (%s) %s template units (V1/V4/IT)\n', KMODE, mat2str(KERNEL, 3));
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
cm = load([B '_code' filesep 'cmap_3d.mat']); CMAP = cm.cmap_3d;
POOL.grey = {'comp_nat', 'nat_9pos4'};
POOL.city = {'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
POOL.jungle = {'comp_back100_jungle', 'comp_half_jungle'};
PLAB = struct('grey', 'grey background: comp\_nat + 9pos', ...
    'city', 'city background: comp\_back100 + comp\_half (city trials) + back\_grid4 + grid\_half', ...
    'jungle', 'jungle background: comp\_back100 + comp\_half (jungle trials)');
CITY_TC = {'comp_back100', 'comp_half'};
COL_T = [46 184 84] / 255; COL_D = [140 71 184] / 255; REF = [.78 .78 .78];
ACOL = [0.15 0.15 0.15; 0.20 0.45 0.80; 0.85 0.40 0.10];
CLS = {'Crocodile', 'Monkey'};
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');

for ip = 1:numel(POOLS_RUN)
    pool = POOLS_RUN{ip}; SETS = POOL.(pool); nK = numel(SETS);
    TRC = struct(); OB = struct();
    for M = 'NF'
        %% per observation: target and distractor traces
        O = struct('ch', [], 'area', [], 'cls', [], 'w', [], 'T', [], 'D', []);
        for k = 1:nK
            ds = SETS{k}; base = regexprep(ds, '_jungle$', ''); bkn = 2 - endsWith(ds, '_jungle');
            L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, ds)), 'Dk'); Dk = L_.Dk;
            if ismember(base, CITY_TC)
                C_ = load(fullfile(CACHE, sprintf('tc_%s_%s_bk%d.mat', M, base, bkn)), 'stimMean', 'tbin'); SM = C_.stimMean;
            else
                R1 = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stimMean', 'tbin');
                R2 = load(fullfile(OUT, sprintf('resp_%s_%s_hi.mat', M, ds)), 'stimMean');
                SM = cat(1, R1.stimMean, R2.stimMean); C_ = R1;
            end
            tbin = double(C_.tbin(:))';
            s = Dk.site; ob = Dk.obs;
            switch SEL
                case 'day5',   pass = s.snrDay >= 5 & ~s.noisy;
                case 'lines',  pass = s.snr >= SNR_TH.(M) & ~s.noisy;
                case 'lines2', pass = s.snr >= SNR_TH.(M) & s.snrDay >= 2 & ~s.noisy;
            end
            r = pass(ob.site);
            ch = s.ch(ob.site(r)); gT = ob.g2(r); gD = ob.g1(r); flip = ob.sg(r) < 0;
            tmp = gT(flip); gT(flip) = gD(flip); gD(flip) = tmp;
            nB = size(SM, 3); X = reshape(SM, [], nB);
            T_ = double(X(sub2ind(size(SM, [1 2]), ch, gT), :)); D_ = double(X(sub2ind(size(SM, [1 2]), ch, gD), :));
            O.ch = [O.ch; ch]; O.area = [O.area; s.area(ob.site(r))]; O.cls = [O.cls; ob.cls(r)]; O.w = [O.w; ob.w(r)];
            O.T = [O.T; T_]; O.D = [O.D; D_];
            fprintf('%s %s %-20s %5d observations, %3d sites\n', pool, M, ds, sum(r), numel(unique(ch)));
        end
        OB.(M) = O;
        for a = 1:3
            r = O.area == a;
            [u, ~, si] = unique(O.ch(r));
            sT = zeros(numel(u), nB); sD = sT;
            Tr = O.T(r, :); Dr = O.D(r, :);
            for b = 1:nB, sT(:, b) = accumarray(si, Tr(:, b), [], @mean); sD(:, b) = accumarray(si, Dr(:, b), [], @mean); end
            n = numel(u);
            TRC.(M)(a) = struct('T', mean(sT, 1), 'D', mean(sD, 1), 'Dif', mean(sT - sD, 1), ...
                'seT', std(sT, 0, 1) / sqrt(n), 'seD', std(sD, 0, 1) / sqrt(n), 'seDif', std(sT - sD, 0, 1) / sqrt(n), 'n', n);
        end
    end
    for a = 1:3
        X = TRC.N(a); Y = TRC.F(a);
        TRC.NF(a) = struct('T', (X.T + Y.T) / 2, 'D', (X.D + Y.D) / 2, 'Dif', (X.Dif + Y.Dif) / 2, ...
            'seT', sqrt(X.seT .^ 2 + Y.seT .^ 2) / 2, 'seD', sqrt(X.seD .^ 2 + Y.seD .^ 2) / 2, ...
            'seDif', sqrt(X.seDif .^ 2 + Y.seDif .^ 2) / 2, 'n', X.n + Y.n);
    end
    MKS = {'N', 'F', 'NF'}; MLAB = {'Monkey N', 'Monkey F', 'N + F (equal weight)'};

    %% trace figure
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 18 22], 'Visible', 'off', ...
        'DefaultAxesFontSize', 7, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off', 'DefaultAxesLineWidth', 0.5);
    x0 = 1.6; w0 = 5.1; gap = 0.65;
    for a = 1:3
        yA = 22 - 1.6 - (a - 1) * 6.9 - 3.4; yDd = yA - 2.05;
        lim = [min(arrayfun(@(m) min(TRC.(m{1})(a).D - TRC.(m{1})(a).seD), MKS)), max(arrayfun(@(m) max(TRC.(m{1})(a).T + TRC.(m{1})(a).seT), MKS))];
        lim = lim + [-0.05 0.08] * diff(lim);
        limD = [min(-0.02, min(arrayfun(@(m) min(TRC.(m{1})(a).Dif - TRC.(m{1})(a).seDif), MKS))), ...
                max(arrayfun(@(m) max(TRC.(m{1})(a).Dif + TRC.(m{1})(a).seDif), MKS))] * 1.1;
        for im = 1:3
            X = TRC.(MKS{im})(a);
            ax = axes(fig, 'Units', 'centimeters', 'Position', [x0 + (im - 1) * (w0 + gap) yA w0 3.2]); hold(ax, 'on');
            band(ax, tbin, X.D, X.seD, COL_D); band(ax, tbin, X.T, X.seT, COL_T);
            plot(ax, tbin, X.D, 'Color', COL_D, 'LineWidth', 1.5); plot(ax, tbin, X.T, 'Color', COL_T, 'LineWidth', 1.5);
            xline(ax, 0, ':', 'Color', [.5 .5 .5]); yline(ax, 0, 'Color', REF, 'LineWidth', 0.5);
            set(ax, 'XLim', [-100 500], 'YLim', lim, 'XTickLabel', []);
            title(ax, sprintf('%s, %s (%d sites)', AREAS{a}, MLAB{im}, X.n), 'FontWeight', 'normal', 'FontSize', 7);
            if im == 1, ylabel(ax, 'normMUA', 'FontSize', 8); end
            if a == 1 && im == 1
                text(ax, 0.03, 0.97, 'animal in RF = target', 'Units', 'normalized', 'Color', COL_T, 'FontSize', 6.5, 'VerticalAlignment', 'top');
                text(ax, 0.03, 0.85, 'animal in RF = distractor', 'Units', 'normalized', 'Color', COL_D, 'FontSize', 6.5, 'VerticalAlignment', 'top');
            end
            ax = axes(fig, 'Units', 'centimeters', 'Position', [x0 + (im - 1) * (w0 + gap) yDd w0 1.75]); hold(ax, 'on');
            band(ax, tbin, X.Dif, X.seDif, [0.2 0.2 0.2]);
            plot(ax, tbin, X.Dif, 'k', 'LineWidth', 1.5);
            xline(ax, 0, ':', 'Color', [.5 .5 .5]); yline(ax, 0, 'Color', REF, 'LineWidth', 0.5);
            patch(ax, [200 500 500 200], limD([1 1 2 2]), [0.5 0.5 0.5], 'FaceAlpha', 0.07, 'EdgeColor', 'none');
            set(ax, 'XLim', [-100 500], 'YLim', limD);
            if im == 1, ylabel(ax, 'T - D', 'FontSize', 8); end
            if a == 3, xlabel(ax, 'Time (ms)', 'FontSize', 8); else, set(ax, 'XTickLabel', []); end
        end
    end
    annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [0.4 20.7 17.5 1.2], 'String', ...
        {sprintf('Pool: %s; sites %s', PLAB.(pool), SLAB.(SEL)), ...
        ['Same sites and pictures in both conditions; band = s.e.m. over sites (trial noise shared by sites not included; ' ...
        'see sameobj\_summary for hierarchical CIs); shaded = late window 200-500 ms']}, ...
        'EdgeColor', 'none', 'FontSize', 7, 'Interpreter', 'tex');
    if WRITE_TRACES
    exportgraphics(fig, fullfile(FIG, sprintf('sameobj_traces_%s_%s.png', pool, SEL)), 'Resolution', 300);
    exportgraphics(fig, fullfile(FIG, sprintf('sameobj_traces_%s_%s.pdf', pool, SEL)), 'ContentType', 'vector');
    save(fullfile(FIG, sprintf('sameobj_traces_%s_%s.mat', pool, SEL)), 'TRC', 'tbin', 'SETS', 'SEL');
    end
    close(fig);
    for a = 1:3
        for im = 1:3
            X = TRC.(MKS{im})(a); lw = tbin >= 200 & tbin <= 500;
            fprintf('  %s %-2s %-3s T-D 200-500 %+.3f (T %.3f, D %.3f), peak T-D %+.3f at %d ms, %d sites\n', pool, AREAS{a}, MKS{im}, ...
                mean(X.Dif(lw)), mean(X.T(lw)), mean(X.D(lw)), max(X.Dif), round(tbin(find(X.Dif == max(X.Dif), 1))), X.n);
        end
    end

    if ~MAKE_MOVIE, continue; end
    %% maps over time: per monkey, area, animal
    TPL = Dk.TPL; GE = cell(1, 2); for c = 1:2, GE{c} = grid_for(TPL(c), PIX); end
    hw = round(WIN_MS / 10 / 2);
    MP = struct();
    for M = 'NF'
        O = OB.(M); TCs = movmean(O.T - O.D, 2 * hw + 1, 2);
        for a = 1:3
            for c = 1:2
                r = O.area == a & O.cls == c;
                [Mp, Wt] = kernel_stack(GE{c}, O.w(r), TCs(r, :), KERNEL(a));
                MP.(M)(a, c).Mp = Mp; MP.(M)(a, c).Wt = Wt;
            end
        end
    end
    for a = 1:3
        for c = 1:2
            wN = min(1, MP.N(a, c).Wt / MIN_W); wF = min(1, MP.F(a, c).Wt / MIN_W);
            MP.NF(a, c).Mp = (wN .* MP.N(a, c).Mp + wF .* MP.F(a, c).Mp) ./ max(wN + wF, eps);
            MP.NF(a, c).Wt = max(MP.N(a, c).Wt, MP.F(a, c).Wt);
        end
    end
    for iq = 1:numel(MOVIE_MK)
        MK = MOVIE_MK{iq}; im = find(strcmp(MKS, MK));
        AL = cell(3, 2); CL = zeros(1, 3);
        for a = 1:3
            v = [];
            for c = 1:2
                AL{a, c} = min(1, MP.(MK)(a, c).Wt / MIN_W) .* GE{c}.mask;
                late = mean(MP.(MK)(a, c).Mp(:, :, tbin >= 200 & tbin <= 500), 3);
                v = [v; late(AL{a, c} > 0.5)]; %#ok<AGROW>
            end
            CL(a) = max(0.04, 0.02 * ceil(prctile(abs(v), 97) / 0.02));
        end
        %% frame strip: 50-ms windows
        WS = 0:50:450;
        fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 26 12], 'Visible', 'off');
        tl = tiledlayout(fig, 6, numel(WS), 'TileSpacing', 'tight', 'Padding', 'compact');
        for a = 1:3
            for c = 1:2
                for q = 1:numel(WS)
                    ax = nexttile(tl);
                    inb = tbin >= WS(q) & tbin < WS(q) + 50;
                    draw_map(ax, GE{c}, mean(MP.(MK)(a, c).Mp(:, :, inb), 3), AL{a, c}, CMAP, CL(a));
                    if a == 1 && c == 1, title(ax, sprintf('%d-%d ms', WS(q), WS(q) + 50), 'FontWeight', 'normal', 'FontSize', 7, 'Visible', 'on'); end
                    if q == 1
                        text(ax, -0.05, 0.5, sprintf('%s %s\n\\pm%.2f', AREAS{a}, lower(CLS{c}), CL(a)), 'Units', 'normalized', ...
                            'HorizontalAlignment', 'right', 'FontSize', 6.5, 'Visible', 'on');
                    end
                end
            end
        end
        title(tl, sprintf('%s, %s, %s: target - distractor on the animal in the RF', MLAB{im}, PLAB.(pool), SLAB.(SEL)), 'FontSize', 8);
        exportgraphics(fig, fullfile(FIG, sprintf('sameobj_frames_%s_%s_%s%s.png', pool, SEL, MK, KSFX)), 'Resolution', 220); close(fig);

        %% movie
        vw = VideoWriter(fullfile(FIG, sprintf('sameobj_movie_%s_%s_%s%s.mp4', pool, SEL, MK, KSFX)), 'MPEG-4');
        vw.FrameRate = 10; vw.Quality = 95; open(vw);
        fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [40 40 1280 900], 'Visible', 'off');
        for b = 1:numel(tbin)
            clf(fig);
            for a = 1:3
                for c = 1:2
                    ax = axes(fig, 'Units', 'pixels', 'Position', [95 + (c - 1) * 560, 640 - (a - 1) * 185, 530, 165]);
                    draw_map(ax, GE{c}, MP.(MK)(a, c).Mp(:, :, b), AL{a, c}, CMAP, CL(a));
                    if a == 1, text(ax, 0.5, 1.12, sprintf('%s in the RF', CLS{c}), 'Units', 'normalized', 'HorizontalAlignment', 'center', 'FontSize', 14, 'Visible', 'on'); end
                    if c == 1, text(ax, -0.03, 0.5, AREAS{a}, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontSize', 18, 'FontWeight', 'bold', 'Color', ACOL(a, :), 'Visible', 'on'); end
                end
                ax = axes(fig, 'Units', 'pixels', 'Position', [1225 655 - (a - 1) * 185 14 135]);
                imagesc(ax, [0 1], linspace(-CL(a), CL(a), 256), linspace(-CL(a), CL(a), 256)'); colormap(ax, CMAP); clim(ax, [-CL(a) CL(a)]);
                set(ax, 'YDir', 'normal', 'XTick', [], 'YAxisLocation', 'right', 'YTick', [-CL(a) 0 CL(a)], 'FontSize', 9, 'TickDir', 'out');
            end
            ax = axes(fig, 'Units', 'pixels', 'Position', [110 60 1050 190]); hold(ax, 'on');
            for a = 1:3
                X = TRC.(MK)(a);
                band(ax, tbin, X.Dif, X.seDif, ACOL(a, :));
                plot(ax, tbin, X.Dif, 'Color', ACOL(a, :), 'LineWidth', 2);
            end
            yline(ax, 0, 'Color', [.6 .6 .6]); xline(ax, 0, ':');
            xline(ax, tbin(b), 'k', 'LineWidth', 2);
            set(ax, 'XLim', [-100 500], 'FontSize', 11, 'TickDir', 'out', 'Box', 'off');
            xlabel(ax, 'Time (ms)'); ylabel(ax, 'Target - distractor');
            legend(ax, findobj(ax, 'Type', 'line', 'LineWidth', 2), fliplr(AREAS), 'Box', 'off', 'Location', 'northwest', 'FontSize', 11);
            annotation(fig, 'textbox', 'Units', 'pixels', 'Position', [10 845 1260 50], 'String', ...
                sprintf('%s, %s pool:  %d to %d ms', MLAB{im}, pool, round(tbin(b) - WIN_MS / 2), round(tbin(b) + WIN_MS / 2)), ...
                'EdgeColor', 'none', 'FontSize', 18, 'FontWeight', 'bold');
            frame = print(fig, '-RGBImage', '-r100');
            writeVideo(vw, imresize(frame, [900 1280]));
        end
        close(vw); close(fig);
        fprintf('  movie %s %s %s written\n', pool, SEL, MK);
    end
end

%% helpers
function band(ax, t, m, se, col)
fill(ax, [t fliplr(t)], [m + se fliplr(m - se)], col, 'FaceAlpha', 0.18, 'EdgeColor', 'none');
end

function GE = grid_for(TP, PIX)
w = TP.w;
bx = [min(real(w)) max(real(w))]; by = [min(imag(w)) max(imag(w))];
GE.xv = (bx(1) - 0.04 * diff(bx)):PIX:(bx(2) + 0.04 * diff(bx));
GE.yv = (by(1) - 0.08 * diff(by)):PIX:(by(2) + 0.08 * diff(by));
[XX, YY] = meshgrid(GE.xv, GE.yv);
GE.mask = inpolygon(XX, YY, real(w), imag(w)); GE.w = w; GE.pix = PIX;
end

function [Mp, Wt] = kernel_stack(GE, w, V, sd)
sz = [numel(GE.yv) numel(GE.xv)]; nB = size(V, 2);
ci = round((real(w) - GE.xv(1)) / GE.pix) + 1; ri = round((imag(w) - GE.yv(1)) / GE.pix) + 1;
ok = ci >= 1 & ci <= sz(2) & ri >= 1 & ri <= sz(1);
lin = sub2ind(sz, ri(ok), ci(ok)); V = V(ok, :);
h = ceil(3 * sd / GE.pix); k = exp(-0.5 * ((-h:h) * GE.pix / sd) .^ 2);
bl = @(X) conv2(conv2(X, k, 'same'), k', 'same');
Wt = bl(reshape(accumarray(lin, 1, [prod(sz) 1]), sz));
Mp = zeros([sz nB], 'single');
for b = 1:nB, Mp(:, :, b) = bl(reshape(accumarray(lin, V(:, b), [prod(sz) 1]), sz)) ./ max(Wt, eps); end
end

function draw_map(ax, GE, Mp, alpha, cmap, cl)
image(ax, GE.xv, GE.yv, ind2rgb(round(rescale(double(Mp), 1, size(cmap, 1), 'InputMin', -cl, 'InputMax', cl)), cmap), 'AlphaData', alpha);
hold(ax, 'on');
plot(ax, real(GE.w([1:end 1])), imag(GE.w([1:end 1])), 'Color', [.25 .25 .25], 'LineWidth', 0.5);
set(ax, 'YDir', 'normal', 'DataAspectRatio', [1 1 1], 'Visible', 'off', 'Color', 'none');
colormap(ax, cmap); clim(ax, [-cl cl]);
end
