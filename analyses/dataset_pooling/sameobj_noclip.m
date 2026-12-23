%% sameobj_noclip.m
% What do the late-modulation maps look like without clipping to the animals?
% Uses the observation table F of sameobj_field.m (field_<pool>_<SEL>.mat):
% every observation in the example picture's frame, value v = example-target
% sign x (animal attended - not attended), RF radius rho (template units).
%
% Columns (rows V1 / V4 / IT, monkeys N + F coverage-weighted):
%   1 clipped      on-object obs, Gaussian kernel per animal, clipped to its
%                  outline (as sameobj_coverage / sameobj_field)
%   2 kernel       on-object obs only, one Gaussian kernel, NO clipping: what
%                  the smoothing alone puts outside the animals (extrapolation)
%   3 RF footprint on-object obs only, each spread evenly over its own RF disc
%                  (true size), NO clipping: where the measured RFs looked
%   4 + background on-object AND background obs (RF centre off both animals),
%                  one kernel, NO clipping: measured values outside the animals
% Opacity: kernel weight / RF count reaching MIN_W (8) = full.
% Band table: mean map value in background pixels nearer the target than the
% other animal, by distance from the target outline (deg), opacity >= 0.5.
%
% Output: results/dataset_pooling/sameobj/field/noclip_<pool>_<SEL>.png/.pdf,
%         noclip_log_<SEL>.txt
% Inputs (workspace, optional): POOLS_RUN, SEL, SFX (field file suffix, e.g. '_tr5_rfk50';
%         the kernel is the one stored in that file)

if ~exist('POOLS_RUN', 'var'), POOLS_RUN = {'grey', 'city'}; end
if ~exist('SEL', 'var'), SEL = 'day5'; end
if ~exist('SFX', 'var'), SFX = ''; end
if strcmp(SEL, 'lines'), STX = 'lines SNR (N > 0.7, F > 0.5)'; elseif strcmp(SEL, 'att'), STX = 'sites with attention effect (p < 0.05)'; else, STX = 'SNR_{day} \geq 5'; end
LOGP = ''; if numel(POOLS_RUN) == 1, LOGP = ['_' POOLS_RUN{1}]; end    % one log per pool when pools run in parallel
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
FIG = fullfile(ROOT, 'results', 'dataset_pooling', 'sameobj', 'field');
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
cm = load([B '_code' filesep 'cmap_3d.mat']); CMAP = cm.cmap_3d;
AREAS = {'V1', 'V4', 'IT'}; MIN_W = 8; PPD = 22.85;          % examples are F 2024 bitmaps
OBJC = [0.85 0.55 0.10; 0.20 0.55 0.85];
EDG = [0 0.5 1 2 3];
COLT = {'Clipped to the animal (current)', 'Kernel, not clipped', 'RF footprint, not clipped', 'Kernel + background RFs, not clipped'};
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
diary(fullfile(FIG, sprintf('noclip_log_%s%s%s.txt', SEL, SFX, LOGP))); diary on
fprintf('\n==== sameobj_noclip %s  SEL %s ====\n', datestr(now), SEL);

for ip = 1:numel(POOLS_RUN)
    pool = POOLS_RUN{ip};
    S = load(fullfile(FIG, sprintf('field_%s_%s%s.mat', pool, SEL, SFX)), 'F', 'ex', 'KERNEL', 'SDPX');
    F = S.F; ex = S.ex; K = S.KERNEL; sz = size(ex.objMask{1});
    cT = ex.cP; cO = 3 - cT;
    mT = ex.objMask{cT}; mO = ex.objMask{cO}; anim = mT | mO;
    dT = bwdist(mT) / PPD; dO = bwdist(mO) / PPD;              % deg from each outline
    bgNearT = ~anim & dT < dO;
    if isfield(S, 'SDPX'), sdpx = S.SDPX; else, sdpx = K * mean(abs(ex.A)); end
    fprintf('\n%s: example %s z %d; kernel SD %s px = %s deg (V1/V4/IT)\n', pool, char(ex.clsName), ex.z, ...
        mat2str(round(sdpx)), mat2str(round(sdpx / PPD, 2)));
    for a = 1:3
        q = F.area == a & ~F.bg;
        r = F.rho(q) .* reshape(abs(ex.A(F.cls(q))), [], 1);
        fprintf('   %s RF radius in the example: median %.0f px = %.2f deg (IQR %.2f-%.2f)\n', AREAS{a}, median(r), median(r) / PPD, prctile(r, 25) / PPD, prctile(r, 75) / PPD);
    end
    MAP = cell(3, 4); AL = MAP; CL = zeros(1, 3);
    for a = 1:3
        sd = sdpx(a);
        for col = 1:4
            mon = struct();
            for M = 'NF'
                base = F.area == a & F.M == M & F.inCrop;
                onO = base & ~F.bg; bgO = base & F.bg & ~F.dropped;
                switch col
                    case 1
                        Vm = zeros(sz); Wm = Vm;
                        for c = 1:2
                            q = onO & F.cls == c;
                            [m_, w_] = kernel_px(F.x(q), F.y(q), F.v(q), sd, sz);
                            Vm(ex.objMask{c}) = m_(ex.objMask{c}); Wm(ex.objMask{c}) = w_(ex.objMask{c});
                        end
                        % overlap pixels belong to the target (drawn on top)
                        q = onO & F.cls == cT; [m_, w_] = kernel_px(F.x(q), F.y(q), F.v(q), sd, sz);
                        Vm(mT) = m_(mT); Wm(mT) = w_(mT);
                    case 2
                        [Vm, Wm] = kernel_px(F.x(onO), F.y(onO), F.v(onO), sd, sz);
                    case 3
                        q = find(onO); r = F.rho(q) .* reshape(abs(ex.A(F.cls(q))), [], 1);
                        [Vm, Wm] = footprint(F.x(q), F.y(q), r, F.v(q), sz);
                    case 4
                        q = onO | bgO;
                        [Vm, Wm] = kernel_px(F.x(q), F.y(q), F.v(q), sd, sz);
                end
                mon.(M) = Vm; mon.(['w' M]) = min(1, Wm / MIN_W);
            end
            MAP{a, col} = (mon.wN .* mon.N + mon.wF .* mon.F) ./ max(mon.wN + mon.wF, eps);
            AL{a, col} = max(mon.wN, mon.wF);
            if col == 1, AL{a, col} = AL{a, col} .* anim; end
        end
        v1 = MAP{a, 1}(AL{a, 1} > 0.5); CL(a) = max(0.04, 0.02 * ceil(prctile(abs(v1), 95) / 0.02));
        % band table
        fprintf('  %s background near the target, mean map value by distance from target outline (deg) %s:\n', AREAS{a}, mat2str(EDG));
        fprintf('      on target (col 1) %+.3f\n', mean(MAP{a, 1}(mT & AL{a, 1} > 0.5)));
        for col = 2:4
            vals = nan(1, numel(EDG) - 1);
            for b = 1:numel(EDG) - 1
                px = bgNearT & dT > EDG(b) & dT <= EDG(b + 1) & AL{a, col} >= 0.5;
                if nnz(px) > 50, vals(b) = mean(MAP{a, col}(px)); end
            end
            fprintf('      %-36s %s\n', COLT{col}, sprintf('%+.3f  ', vals));
        end
    end

    %% figure
    cw = 5.0; rh = cw * sz(1) / sz(2) + 0.45; top = 1.4; W = 4 * cw + 0.9; H = 3 * rh + top + 1.3;
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 W H], 'Visible', 'off', 'DefaultAxesFontSize', 6.5);
    for a = 1:3
        y0 = H - top - a * rh + 0.2;
        for col = 1:4
            ax = axes(fig, 'Units', 'centimeters', 'Position', [0.7 + (col - 1) * cw, y0, cw - 0.2, rh - 0.45]);
            show(ax, ex, MAP{a, col}, AL{a, col}, OBJC, CMAP, CL(a), cT);
            if a == 1, title(ax, COLT{col}, 'FontWeight', 'normal', 'FontSize', 7.5); end
            if col == 1, ylabel(ax, AREAS{a}, 'FontWeight', 'bold', 'FontSize', 9, 'Color', 'k'); end
        end
        ax = axes(fig, 'Units', 'centimeters', 'Position', [W - cw + 0.5, y0 - 0.3, cw - 1.6, 0.13]);
        nc = size(CMAP, 1); image(ax, permute(CMAP, [3 1 2]));
        set(ax, 'XTick', [1 (nc + 1) / 2 nc], 'XTickLabel', {sprintf('%.2f', -CL(a)), '0', sprintf('+%.2f', CL(a))}, 'YTick', [], 'FontSize', 5.5, 'TickLength', [0 0]);
    end
    PT = struct('grey', 'Grey background', 'city', 'City background', 'jungle', 'Jungle background');
    annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [0.3 H - 1.05 W - 0.6 0.9], 'String', ...
        sprintf('%s: late modulation (200-500 ms), %s target attended - other attended, with and without clipping to the animals', ...
        PT.(pool), lower(char(ex.clsName))), 'EdgeColor', 'none', 'FontSize', 9, 'FontWeight', 'bold');
    ax = axes(fig, 'Units', 'centimeters', 'Position', [0.3 0.05 W - 0.6 0.9], 'Visible', 'off');
    text(ax, 0, 0.5, {['normMUA, N + F, ' STX '. Columns 1-3: RFs on one animal only. Column 3 spreads each observation over its own RF disc; column 4 adds RFs whose centre is off both animals.'], ...
        sprintf('Smoothing s.d. V1 / V4 / IT = %.1f / %.1f / %.1f deg. Opacity: full from 8 observations (kernel weight or overlapping RFs). Thick outline = target.', sdpx / PPD)}, 'FontSize', 6, 'Interpreter', 'tex', 'Color', [.25 .25 .25]);
    exportgraphics(fig, fullfile(FIG, sprintf('noclip_%s_%s%s.png', pool, SEL, SFX)), 'Resolution', 250);
    exportgraphics(fig, fullfile(FIG, sprintf('noclip_%s_%s%s.pdf', pool, SEL, SFX)), 'ContentType', 'vector');
    close(fig);
end
diary off

%% ===================================================================
function [Mp, Wt] = kernel_px(x, y, v, sd, sz)
h = ceil(3 * sd); szp = sz + 2 * h;
ci = round(x) + h; ri = round(y) + h;
ok = ci >= 1 & ci <= szp(2) & ri >= 1 & ri <= szp(1) & isfinite(v);
A = accumarray([ri(ok) ci(ok)], v(ok), szp); Nn = accumarray([ri(ok) ci(ok)], 1, szp);
k = exp(-0.5 * ((-h:h) / sd) .^ 2);
bl = @(X) conv2(conv2(X, k, 'same'), k', 'same');
Wt = bl(Nn); Mp = bl(A) ./ max(Wt, eps);
Wt = Wt(h + (1:sz(1)), h + (1:sz(2))); Mp = Mp(h + (1:sz(1)), h + (1:sz(2)));
end

function [Mp, Wt] = footprint(x, y, r, v, sz)
% each observation adds its value evenly over its RF disc
S = zeros(sz); Wt = S;
for j = 1:numel(x)
    if ~isfinite(v(j)), continue; end
    c1 = max(1, floor(x(j) - r(j))); c2 = min(sz(2), ceil(x(j) + r(j)));
    r1 = max(1, floor(y(j) - r(j))); r2 = min(sz(1), ceil(y(j) + r(j)));
    if c1 > c2 || r1 > r2, continue; end
    [XX, YY] = meshgrid(c1:c2, r1:r2); d = (XX - x(j)) .^ 2 + (YY - y(j)) .^ 2 <= r(j) ^ 2;
    S(r1:r2, c1:c2) = S(r1:r2, c1:c2) + v(j) * d; Wt(r1:r2, c1:c2) = Wt(r1:r2, c1:c2) + d;
end
Mp = S ./ max(Wt, eps);
end

function show(ax, ex, Mp, al, OBJC, cmap, cl, cT)
g = mean(double(ex.img), 3) / 255; g = 0.55 + 0.45 * g;
rgb = repmat(g, 1, 1, 3);
C = ind2rgb(round(rescale(Mp, 1, size(cmap, 1), 'InputMin', -cl, 'InputMax', cl)), cmap);
al = 0.92 * min(1, al);
rgb = (1 - al) .* rgb + al .* C;
image(ax, rgb); hold(ax, 'on');
for c = 1:2
    p = ex.poly{c};
    plot(ax, real(p([1:end 1])) - ex.x0, ex.y0 - imag(p([1:end 1])), '-', 'Color', OBJC(c, :), 'LineWidth', 0.5 + 0.8 * (c == cT));
end
axis(ax, 'image'); set(ax, 'XTick', [], 'YTick', [], 'Box', 'on', 'XColor', [.7 .7 .7], 'YColor', [.7 .7 .7]);
end
