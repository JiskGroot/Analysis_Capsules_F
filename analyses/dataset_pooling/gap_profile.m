%% gap_profile.m
% Growth-cone extent test: is attentional modulation outside the target bound
% to the object (fixed reach from the target outline) or does it fill the
% background until the other animal (reach scales with the gap)?
%
% Every background observation (site x layout, RF centre on neither animal) is
% placed on a virtual target -> gap -> distractor line using ITS OWN layout:
%   dT  = RF centre -> outline of the nearer animal (deg)   (the "target" side)
%   dD  = RF centre -> outline of the farther animal (deg)
%   ang = angle at the RF centre between the nearest outline points of both
%         animals: >= GAP_ANG -> in the gap between them, <= OPEN_ANG -> open
%         side (behind the nearer animal, other animal further away)
%   G   = dT + dD (gap width along that line, gap obs only); s = dT / G
%   fT, fD = fraction of the RF disc on the nearer / farther animal (spill)
%   v   = late(nearer animal target) - late(nearer animal distractor)
% The swap measure is antisymmetric: the same obs seen with the other animal
% as target sits at (dD, -v). The far half of every profile is that mirror.
% On-object observations (sameobj_pool) give the target-interior profile vs
% depth of the RF centre inside the outline.
%
% Models, gap obs only, site-weighted LS, 10-fold leave-sites-out CV:
%   M0 spill      v = b (fT - fD)
%   M1 fixed      v = b (fT - fD) + a [exp(-dT/L) - exp(-dD/L)]          L in deg
%   M2 scaled     v = b (fT - fD) + a [exp(-dT/(kG)) - exp(-dD/(kG))]    = f(s) only
%   M3 both       M1 + M2 shape terms
% Object-bound growth cones -> M1 wins, L ~ RF size; fill-until-distractor -> M2 wins.
% Blocking test: open side - gap side at matched dT and dD (cells of dT 0.5 x
%   dD 1 deg x monkey x dataset; dataset matching is essential: without it grey
%   showed a spurious +.03-.05 from the 9pos / comp_nat mix). Under a pure
%   distance gradient the difference is 0; if objects stop the spread it is > 0.
% Far off-object: RF disc fully off both animals, centre >= 2 RF radii from the
%   nearer outline (no spill possible), as a fraction of on-object modulation.
%
% Output: results/dataset_pooling/gap/
%   gapobs_<pool>_<SEL>.mat   table B (background obs), table I (interior obs)
%   gap_<pool>_<SEL>.png/.pdf rows V1/V4/IT; cols: line profile (deg) by gap
%                             width | same vs relative position s | gap vs open
%                             side | model comparison
%   gap_models_<SEL>.png/.pdf summary across pools
%   gap_log_<SEL>.txt
%
% Inputs (workspace, optional): POOLS_RUN, SEL ('lines' | 'day5'), NBOOT, REBUILD

if ~exist('POOLS_RUN', 'var'), POOLS_RUN = {'grey', 'city', 'jungle'}; end
if ~exist('SEL', 'var'), SEL = 'lines'; end
if ~exist('NBOOT', 'var'), NBOOT = 500; end
if ~exist('REBUILD', 'var'), REBUILD = false; end
IT_MAXF = 0.10; GAP_ANG = 120; OPEN_ANG = 60; NFOLD = 10;
SNR_TH = struct('N', 0.7, 'F', 0.5);
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
OUT = [ROOT 'results\dataset_pooling'];
CACHE = fullfile(OUT, 'sameobj', 'cache'); FIG = fullfile(OUT, 'gap');
if ~isfolder(FIG), mkdir(FIG); end
POOL.grey = {'comp_nat', 'nat_9pos4'};
POOL.city = {'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
POOL.jungle = {'comp_back100_jungle', 'comp_half_jungle'};
PPD.N = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}, ...
    {25.86, 22.85, 25.86, 28.93, 22.85, 25.62});
PPD.F = containers.Map({'comp_nat', 'nat_9pos4', 'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'}, ...
    {22.85, 22.85, 22.85, 22.85, 22.85, 25.62});
AREAS = {'V1', 'V4', 'IT'};
[gx, gy] = meshgrid(linspace(-1, 1, 9)); in_ = gx .^ 2 + gy .^ 2 <= 1; DISC = gx(in_) + 1i * gy(in_);
LGRID = exp(linspace(log(0.1), log(30), 36));        % L (deg)
KGRID = exp(linspace(log(0.02), log(2), 30));        % k (fraction of gap)
CG = [0.62 0.80 0.62; 0.30 0.62 0.40; 0.08 0.36 0.20];   % narrow -> wide gap (green = target)
CO = [0.45 0.45 0.45]; CGAP = [0.18 0.55 0.34]; CPU = [0.48 0.27 0.62];
CM = [0.70 0.70 0.70; 0.35 0.35 0.35; 0.18 0.55 0.34; 0.48 0.27 0.62];
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
diary(fullfile(FIG, sprintf('gap_log_%s.txt', SEL))); diary on
fprintf('\n==== gap_profile %s  SEL %s  gap ang >= %d, open ang <= %d ====\n', datestr(now), SEL, GAP_ANG, OPEN_ANG);
rng(1);
SUM = struct();

for ip = 1:numel(POOLS_RUN)
    pool = POOLS_RUN{ip}; SETS = POOL.(pool);
    fo = fullfile(FIG, sprintf('gapobs_%s_%s.mat', pool, SEL));
    if isfile(fo) && ~REBUILD
        L_ = load(fo, 'B', 'I'); B = L_.B; I = L_.I;
    else
        [B, I] = build(SETS, SEL, SNR_TH, CACHE, OUT, PPD, DISC, IT_MAXF);
        save(fo, 'B', 'I', 'SETS', 'SEL');
    end
    B.side = zeros(height(B), 1); B.side(B.ang >= GAP_ANG) = 1; B.side(B.ang <= OPEN_ANG) = 2;
    B.G = B.dT + B.dD; B.s = B.dT ./ B.G;
    Bg = B(B.side == 1, :);
    GE = round(quantile(Bg.G, [1 2] / 3) * 2) / 2; GEDG = [0 GE inf];
    fprintf('\n##### %s: %d bg obs (gap %d, open %d), %d interior obs; gap-width groups < %.1f | %.1f-%.1f | > %.1f deg\n', ...
        pool, height(B), height(Bg), sum(B.side == 2), height(I), GE(1), GE(1), GE(2), GE(2));

    fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 34 23.5], 'Color', 'w');
    for a = 1:3
        Ba = B(B.area == a, :); Ga = Ba(Ba.side == 1, :); Ia = I(I.area == a, :);
        rmed = median(Ba.rDeg);
        mOn = site_boot(table(Ia.M, Ia.ch, Ia.v, 'VariableNames', {'M', 'ch', 'v'}), 0);
        fprintf('\n-- %s %s: gap obs %d (N %d / F %d sites), open obs %d, median RF radius %.2f deg, on-object mean %+.3f\n', ...
            pool, AREAS{a}, height(Ga), numel(unique(Ga.ch(Ga.M == "N"))), numel(unique(Ga.ch(Ga.M == "F"))), sum(Ba.side == 2), rmed, mOn);

        %% A: line profile in deg, by gap width (near half solid, mirror dashed) + interior
        ax = axes(fig, 'Units', 'centimeters', 'Position', [2.0 16.0 - (a - 1) * 6.6 6.6 4.8]); hold(ax, 'on');
        DI = -3:0.5:0; ci = DI(1:end - 1) + 0.25;
        [mu, lo, hi] = prof(Ia.M, Ia.ch, Ia.v, Ia.depth, DI, NBOOT);
        band(ax, ci, mu, lo, hi, [0.1 0.1 0.1], '-');
        DE = 0:0.5:12; ce = DE(1:end - 1) + 0.25;
        for gi = 1:3
            q = Ga(Ga.G >= GEDG(gi) & Ga.G < GEDG(gi + 1), :);
            [mu, lo, hi] = prof(q.M, q.ch, q.v, q.dT, DE, NBOOT); band(ax, ce, mu, lo, hi, CG(gi, :), '-');
            [mu, lo, hi] = prof(q.M, q.ch, -q.v, q.dD, DE, NBOOT); band(ax, ce, mu, lo, hi, CG(gi, :), '--');
            xline(ax, median(q.G), ':', 'Color', CG(gi, :), 'LineWidth', 1);
        end
        yline(ax, 0, 'Color', [0.78 0.78 0.78], 'LineWidth', 0.5); xline(ax, 0, 'Color', [0.78 0.78 0.78], 'LineWidth', 0.5);
        xlim(ax, [-4 12]); fmt(ax);
        % object extents along the line (medians): target [-chord, 0], distractor [gap, gap + chord] per gap group
        yl = ylim(ax); h = 0.045 * diff(yl);
        rectangle(ax, 'Position', [-median(Ga.chT) yl(1) median(Ga.chT) h], 'FaceColor', CGAP, 'EdgeColor', 'none');
        text(ax, -median(Ga.chT) / 2, yl(1) + h, 'target', 'FontSize', 5.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', CGAP);
        for gi = 1:3
            q = Ga(Ga.G >= GEDG(gi) & Ga.G < GEDG(gi + 1), :);
            rectangle(ax, 'Position', [median(q.G) yl(1) + (gi - 1) * 1.15 * h median(q.chD) h], 'FaceColor', CPU, 'EdgeColor', CG(gi, :), 'LineWidth', 1);
        end
        text(ax, 11.9, yl(1) + 3.6 * h, 'distractor', 'FontSize', 5.5, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'Color', CPU);
        ylim(ax, yl);
        ylabel(ax, sprintf('%s\nT - D modulation', AREAS{a}), 'FontSize', 8);
        if a == 1, title(ax, 'Along the line (deg from target outline)', 'FontSize', 8, 'FontWeight', 'normal'); end
        if a == 3, xlabel(ax, 'distance from target outline (deg)', 'FontSize', 8); end
        if a == 1
            text(ax, -2.9, 0, 'target interior', 'FontSize', 6, 'VerticalAlignment', 'bottom', 'Color', [0.2 0.2 0.2]);
            for gi = 1:3
                lab = {sprintf('gap < %.1f', GE(1)), sprintf('gap %.1f-%.1f', GE), sprintf('gap > %.1f', GE(2))};
                text(ax, 0.98, 0.98 - 0.09 * gi, lab{gi}, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontSize', 6, 'Color', CG(gi, :));
            end
        end

        %% B: relative position in the gap
        ax = axes(fig, 'Units', 'centimeters', 'Position', [10.3 16.0 - (a - 1) * 6.6 6.6 4.8]); hold(ax, 'on');
        SE = 0:0.05:1; cs = SE(1:end - 1) + 0.025;
        for gi = 1:3
            q = Ga(Ga.G >= GEDG(gi) & Ga.G < GEDG(gi + 1), :);
            [mu, lo, hi] = prof(q.M, q.ch, q.v, q.s, SE, NBOOT); band(ax, cs, mu, lo, hi, CG(gi, :), '-');
            [mu, lo, hi] = prof(q.M, q.ch, -q.v, 1 - q.s, SE, NBOOT); band(ax, cs, mu, lo, hi, CG(gi, :), '--');
        end
        tbx = median(Ga.chT ./ Ga.G); dbx = median(Ga.chD ./ Ga.G);
        plot(ax, [-tbx 0], [mOn mOn], 'k-', 'LineWidth', 2); plot(ax, [1 1 + dbx], -[mOn mOn], 'k-', 'LineWidth', 2);
        yline(ax, 0, 'Color', [0.78 0.78 0.78], 'LineWidth', 0.5); xline(ax, 0.5, 'Color', [0.78 0.78 0.78], 'LineWidth', 0.5);
        xlim(ax, [-tbx - 0.05, 1 + dbx + 0.05]); fmt(ax); set(ax, 'XTick', [0 0.25 0.5 0.75 1], 'XTickLabel', {'target', '.25', '.5', '.75', 'dist.'});
        yl = ylim(ax); h = 0.045 * diff(yl);
        rectangle(ax, 'Position', [-tbx yl(1) tbx h], 'FaceColor', CGAP, 'EdgeColor', 'none');
        rectangle(ax, 'Position', [1 yl(1) dbx h], 'FaceColor', CPU, 'EdgeColor', 'none'); ylim(ax, yl);
        if a == 1, title(ax, 'Relative position in the gap (dT / gap)', 'FontSize', 8, 'FontWeight', 'normal'); end
        if a == 3, xlabel(ax, 'position between outlines', 'FontSize', 8); end

        %% C: gap side vs open side at the same distance from the target
        ax = axes(fig, 'Units', 'centimeters', 'Position', [18.6 16.0 - (a - 1) * 6.6 6.6 4.8]); hold(ax, 'on'); axC = ax;
        DC = 0:0.5:6; cc = DC(1:end - 1) + 0.25;
        q = Ba(Ba.side == 2, :); [mu, lo, hi] = prof(q.M, q.ch, q.v, q.dT, DC, NBOOT); band(ax, cc, mu, lo, hi, CO, '-');
        q = Ga; [mu, lo, hi] = prof(q.M, q.ch, q.v, q.dT, DC, NBOOT); band(ax, cc, mu, lo, hi, CGAP, '-');
        yline(ax, 0, 'Color', [0.78 0.78 0.78], 'LineWidth', 0.5); xlim(ax, [0 6]); fmt(ax);
        if a == 1
            title(ax, 'Gap side vs open side', 'FontSize', 8, 'FontWeight', 'normal');
            text(ax, 0.98, 0.92, 'in gap (other animal ahead)', 'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontSize', 6, 'Color', CGAP);
            text(ax, 0.98, 0.82, 'open side (behind target)', 'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontSize', 6, 'Color', CO);
        end
        if a == 3, xlabel(ax, 'distance from target outline (deg)', 'FontSize', 8); end
        for b_ = 1:numel(cc)
            g_ = Ba.dT >= DC(b_) & Ba.dT < DC(b_ + 1);
            if b_ <= 6, fprintf('   dT %.1f-%.1f: gap %+.3f (n %d) open %+.3f (n %d)\n', DC(b_), DC(b_ + 1), ...
                    mean(Ba.v(g_ & Ba.side == 1)), sum(g_ & Ba.side == 1), mean(Ba.v(g_ & Ba.side == 2)), sum(g_ & Ba.side == 2)); end
        end

        %% D: models
        R = models(Ga, LGRID, KGRID, NFOLD, NBOOT);
        R.rmed = rmed; R.mOn = mOn; R.n = height(Ga);
        % blocking: open side vs gap side matched on BOTH dT and dD (cell fixed effects)
        [R.blk, R.blkci, R.nblk] = blocking(Ba(Ba.side > 0, :), NBOOT, false);
        [R.blkOff, R.blkOffci, R.nblkOff] = blocking(Ba(Ba.side > 0, :), NBOOT, true);
        % far off-object modulation: RF fully off, centre >= 2 RF radii from the nearer outline
        q = Ba(Ba.fT == 0 & Ba.dT >= 2 * Ba.rDeg, :);
        [R.far, R.farlo, R.farhi, R.farns] = site_boot(table(q.M, q.ch, q.v, 'VariableNames', {'M', 'ch', 'v'}), NBOOT);
        SUM.(pool)(a) = R;
        fprintf('   far off-object (RF fully off, dT >= 2 RF radii): %+.3f [%+.3f %+.3f], %d sites, = %.0f%% of on-object\n', ...
            R.far, R.farlo, R.farhi, R.farns, 100 * R.far / mOn);
        fprintf('   open - gap matched on dT and dD: %+.3f [%+.3f %+.3f] (%d obs in shared cells); RF fully off: %+.3f [%+.3f %+.3f] (%d)\n', ...
            R.blk, R.blkci, R.nblk, R.blkOff, R.blkOffci, R.nblkOff);
        fprintf('   CV R2 (x100, vs zero): M0 %.2f  M1 %.2f  M2 %.2f  M3 %.2f\n', 100 * R.r2);
        fprintf('   M2 - M1: %+.3f [%+.3f %+.3f] (x100), sites %d\n', 100 * R.d21, 100 * R.d21ci, R.nsite);
        fprintf('   full-data fits: M1 L = %.2f deg (%.1f RF radii) a %+.3f b %+.3f | M2 k = %.2f of gap a %+.3f b %+.3f\n', ...
            R.L, R.L / rmed, R.p1(2), R.p1(1), R.k, R.p2(2), R.p2(1));
        fprintf('   M3: L %.2f deg (a %+.3f), k %.2f (a %+.3f), b %+.3f\n', R.L3, R.p3(2), R.k3, R.p3(3), R.p3(1));
        fprintf('   per monkey M2 - M1 (x100): N %+.3f, F %+.3f;  RF fully off (fT=0): M2 - M1 %+.3f [%+.3f %+.3f], n %d\n', ...
            100 * R.d21M, 100 * R.d21off, 100 * R.d21offci, R.noff);
        ax = axes(fig, 'Units', 'centimeters', 'Position', [27.0 16.0 - (a - 1) * 6.6 5.6 4.8]); hold(ax, 'on');
        for mi = 1:4, bar(ax, mi, 100 * R.r2(mi), 0.7, 'FaceColor', CM(mi, :), 'EdgeColor', 'none'); end
        set(ax, 'XTick', 1:4, 'XTickLabel', {'spill', 'fixed', 'scaled', 'both'}); fmt(ax); xlim(ax, [0.4 4.6]);
        ylabel(ax, 'CV R^2 (%)', 'FontSize', 8);
        text(ax, 0.02, 0.98, sprintf('scaled - fixed %+.2f%%\n[%+.2f %+.2f]\nL %.1f deg, k %.2f', 100 * R.d21, 100 * R.d21ci, R.L, R.k), ...
            'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 6);
        if a == 1, title(ax, 'Models (gap obs)', 'FontSize', 8, 'FontWeight', 'normal'); end
        text(axC, 0.02, 0.04, sprintf('open - gap, matched dT & dD: %+.3f [%+.3f %+.3f]', R.blk, R.blkci), ...
            'Units', 'normalized', 'FontSize', 6, 'VerticalAlignment', 'bottom');
    end
    annotation(fig, 'textbox', 'Units', 'centimeters', 'Position', [1 22.0 32 1.3], 'EdgeColor', 'none', 'FontSize', 8, 'String', ...
        sprintf(['%s background, %s SNR, N+F (mean of monkeys, 95%% CI over sites). Solid = observation as measured (nearer animal = target); ' ...
        'dashed = the same observation seen with the other animal as target (mirror, by construction). Black = RF centre inside the target. Bars at the bottom = median extent of the target (green) and distractor (purple, per gap group) along the line. ' ...
        'Fixed reach: object-bound growth cones; scaled reach: modulation fills the gap up to the other animal.'], pool, SEL));
    exportgraphics(fig, fullfile(FIG, sprintf('gap_%s_%s.png', pool, SEL)), 'Resolution', 200);
    exportgraphics(fig, fullfile(FIG, sprintf('gap_%s_%s.pdf', pool, SEL)), 'ContentType', 'vector');
    close(fig);
end

%% summary across pools
pl = fieldnames(SUM); np = numel(pl);
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 30 7.5], 'Color', 'w');
PC = [0.55 0.55 0.55; 0.20 0.45 0.70; 0.15 0.55 0.30];
TT = {'Far off-object (RF off, >= 2 RF radii)', 'Open - gap side (matched dT, dD)', 'Scaled - fixed reach (CV R^2)', 'Fixed reach L'};
for pnl = 1:4
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.6 + (pnl - 1) * 7.2 1.3 5.6 4.9]); hold(ax, 'on');
    for i = 1:np
        for a = 1:3
            R = SUM.(pl{i})(a); x = a + (i - (np + 1) / 2) * 0.22;
            switch pnl
                case 1, y = R.far / R.mOn; lo = R.farlo / R.mOn; hi = R.farhi / R.mOn;
                case 2, y = R.blk; lo = R.blkci(1); hi = R.blkci(2);
                case 3, y = 100 * R.d21; lo = 100 * R.d21ci(1); hi = 100 * R.d21ci(2);
                case 4, y = R.L; lo = NaN; hi = NaN;
            end
            if isfinite(lo), plot(ax, [x x], [lo hi], '-', 'Color', PC(i, :), 'LineWidth', 1); end
            plot(ax, x, y, 'o', 'Color', PC(i, :), 'MarkerFaceColor', PC(i, :), 'MarkerSize', 4);
            if pnl == 4, plot(ax, x, R.rmed, '_', 'Color', PC(i, :), 'MarkerSize', 6); end
        end
    end
    if pnl < 4, yline(ax, 0, 'Color', [0.78 0.78 0.78]); else, set(ax, 'YScale', 'log'); end
    set(ax, 'XTick', 1:3, 'XTickLabel', AREAS); xlim(ax, [0.5 3.5]); fmt(ax);
    title(ax, TT{pnl}, 'FontSize', 8, 'FontWeight', 'normal', 'Interpreter', 'none');
    switch pnl
        case 1, ylabel(ax, 'fraction of on-object modulation', 'FontSize', 8);
            for i = 1:np, text(ax, 0.02, 0.98 - 0.08 * (i - 1), pl{i}, 'Units', 'normalized', 'Color', PC(i, :), 'FontSize', 7, 'VerticalAlignment', 'top'); end
        case 2, ylabel(ax, 'T - D modulation difference', 'FontSize', 8);
        case 3, ylabel(ax, 'CV R^2 difference (%)', 'FontSize', 8);
        case 4, ylabel(ax, 'deg (dash = median RF radius)', 'FontSize', 8);
    end
end
exportgraphics(fig, fullfile(FIG, sprintf('gap_models_%s.png', SEL)), 'Resolution', 200);
exportgraphics(fig, fullfile(FIG, sprintf('gap_models_%s.pdf', SEL)), 'ContentType', 'vector');
close(fig);
save(fullfile(FIG, sprintf('gap_models_%s.mat', SEL)), 'SUM', 'LGRID', 'KGRID', 'GAP_ANG', 'OPEN_ANG', 'SEL');
diary off

%% ===================================================================
function [B, I] = build(SETS, SEL, SNR_TH, CACHE, OUT, PPD, DISC, IT_MAXF)
B = cell(0, 1); I = cell(0, 1);
for k = 1:numel(SETS)
    tag = SETS{k}; ds = regexprep(tag, '_jungle$', '');
    for M = 'NF'
        L_ = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, tag)), 'Dk'); Dk = L_.Dk;
        R = load(fullfile(OUT, sprintf('resp_%s_%s.mat', M, ds)), 'stim'); st = R.stim; TPL = Dk.TPL;
        s = Dk.site; ppd = PPD.(M)(ds);
        switch SEL
            case 'lines', pass = s.snr >= SNR_TH.(M) & ~s.noisy;
            case 'day5',  pass = s.snrDay >= 5 & ~s.noisy;
        end
        Lv = @(rw, g) Dk.L(sub2ind(size(Dk.L), rw, g)); Ev = @(rw, g) Dk.E(sub2ind(size(Dk.E), rw, g));
        key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
        i2 = find(st.fg == 2 & Dk.cnt > 0); i1 = find(st.fg == 1 & Dk.cnt > 0);
        [f_, loc] = ismember(key(i2, :), key(i1, :), 'rows'); pairs = [i2(f_), i1(loc(f_))];
        keep = find(pass); sc = s.c(keep); sr = s.r(keep); sa = s.area(keep); Dp = sc + sr .* DISC.';
        ob = Dk.obs; okO = pass(ob.site);
        for j = 1:size(pairs, 1)
            g2 = pairs(j, 1); g1 = pairs(j, 2); cP = st.cls(g2); cS = 3 - cP;
            pP = st.aP(g2) * TPL(cP).w + st.bP(g2);
            if st.refl(g2), pS = st.aS(g2) * conj(TPL(cS).w) + st.bS(g2); else, pS = st.aS(g2) * TPL(cS).w + st.bS(g2); end
            % --- interior (on-object obs of this layout): depth of the RF centre
            r = find(okO & ob.j == j);
            if ~isempty(r)
                c = s.c(ob.site(r)); own = ob.sg(r) > 0;
                d = zeros(numel(r), 1); inn = false(numel(r), 1);
                if any(own),  d(own) = near_poly(c(own), pP);   inn(own) = inpolygon(real(c(own)), imag(c(own)), real(pP), imag(pP)); end
                if any(~own), d(~own) = near_poly(c(~own), pS); inn(~own) = inpolygon(real(c(~own)), imag(c(~own)), real(pS), imag(pS)); end
                rw = s.row(ob.site(r)); v = ob.sg(r) .* (Lv(rw, g2 * ones(numel(r), 1)) - Lv(rw, g1 * ones(numel(r), 1)));
                n = sum(inn);
                if n, I{end + 1, 1} = table(repmat(string(M), n, 1), repmat(k, n, 1), s.ch(ob.site(r(inn))), s.area(ob.site(r(inn))), ...
                        -d(inn) / ppd, v(inn), 'VariableNames', {'M', 'k', 'ch', 'area', 'depth', 'v'}); end %#ok<AGROW>
            end
            % --- background
            cOn = inpolygon(real(sc), imag(sc), real(pP), imag(pP)) | inpolygon(real(sc), imag(sc), real(pS), imag(pS));
            c0 = find(~cOn); if isempty(c0), continue; end
            [dP, qP] = near_poly(sc(c0), pP); [dS, qS] = near_poly(sc(c0), pS); nearP = dP <= dS;
            P_ = Dp(c0, :);
            fP = mean(reshape(inpolygon(real(P_(:)), imag(P_(:)), real(pP), imag(pP)), size(P_)), 2);
            fS = mean(reshape(inpolygon(real(P_(:)), imag(P_(:)), real(pS), imag(pS)), size(P_)), 2);
            fN = fP; fN(~nearP) = fS(~nearP); fF = fS; fF(~nearP) = fP(~nearP);
            qN = qP; qN(~nearP) = qS(~nearP); qF = qS; qF(~nearP) = qP(~nearP);
            isIT = sa(c0) == 3;
            ok = (~isIT & fF == 0) | (isIT & fF <= IT_MAXF);
            if ~any(ok), continue; end
            c0 = c0(ok); nearP = nearP(ok); fN = fN(ok); fF = fF(ok); qN = qN(ok); qF = qF(ok);
            dn = min(dP(ok), dS(ok)); df = max(dP(ok), dS(ok));
            z = sc(c0); ang = abs(angle((qF - z) ./ (qN - z))) * 180 / pi;
            % extent of each animal along the line RF -> nearest outline point (where it starts and ends)
            chT = zeros(numel(c0), 1); chD = chT;
            if any(nearP),  chT(nearP) = chord_len(z(nearP), qN(nearP), pP);   chD(nearP) = chord_len(z(nearP), qF(nearP), pS); end
            if any(~nearP), chT(~nearP) = chord_len(z(~nearP), qN(~nearP), pS); chD(~nearP) = chord_len(z(~nearP), qF(~nearP), pP); end
            rw = s.row(keep(c0)); n = numel(c0);
            mP = Lv(rw, g2 * ones(n, 1)) - Lv(rw, g1 * ones(n, 1));
            eP = Ev(rw, g2 * ones(n, 1)) - Ev(rw, g1 * ones(n, 1));
            sg = 2 * nearP - 1;
            B{end + 1, 1} = table(repmat(string(M), n, 1), repmat(k, n, 1), s.ch(keep(c0)), sa(c0), j * ones(n, 1), ...
                dn / ppd, df / ppd, ang, fN, fF, sr(c0) / ppd, sg .* mP, sg .* eP, chT / ppd, chD / ppd, 'VariableNames', ...
                {'M', 'k', 'ch', 'area', 'lay', 'dT', 'dD', 'ang', 'fT', 'fD', 'rDeg', 'v', 'vE', 'chT', 'chD'}); %#ok<AGROW>
        end
        fprintf('built %s %s\n', M, tag);
    end
end
B = vertcat(B{:}); I = vertcat(I{:});
end

function R = models(T, LGRID, KGRID, NFOLD, NBOOT)
% site-weighted LS; folds and bootstrap over sites (monkey x channel)
key = T.M + "_" + string(T.ch); [uk, ~, sid] = unique(key); ns = numel(uk);
w = 1 ./ accumarray(sid, 1); w = w(sid);
X0 = T.fT - T.fD; v = T.v; dT = T.dT; dD = T.dD; G = T.G;
S1 = @(L) exp(-dT / L) - exp(-dD / L);
S2 = @(kk) exp(-dT ./ (kk * G)) - exp(-dD ./ (kk * G));
fold = mod(randperm(ns)', NFOLD) + 1; fold = fold(sid);
pred = zeros(numel(v), 4);
for f = 1:NFOLD
    tr = fold ~= f; te = ~tr;
    [~, p0] = wls(X0(tr), v(tr), w(tr)); pred(te, 1) = X0(te) * p0;
    [~, ~, L] = gridfit(@(L) [X0 S1(L)], LGRID, v, w, tr); X1 = [X0 S1(L)]; p = wlsp(X1(tr, :), v(tr), w(tr)); pred(te, 2) = X1(te, :) * p;
    [~, ~, kk] = gridfit(@(kk) [X0 S2(kk)], KGRID, v, w, tr); X2 = [X0 S2(kk)]; p = wlsp(X2(tr, :), v(tr), w(tr)); pred(te, 3) = X2(te, :) * p;
    [L3, k3] = gridfit2(X0, S1, S2, LGRID, KGRID, v, w, tr); Xb = [X0 S1(L3) S2(k3)]; p = wlsp(Xb(tr, :), v(tr), w(tr)); pred(te, 4) = Xb(te, :) * p;
end
den = sum(w .* v .^ 2); e2 = (v - pred) .^ 2;
R.r2 = 1 - sum(w .* e2) / den;
ds = accumarray(sid, w .* (e2(:, 2) - e2(:, 3))); dn = accumarray(sid, w .* v .^ 2);
R.d21 = sum(ds) / sum(dn); R.nsite = ns;
bs = zeros(NBOOT, 1); for i = 1:NBOOT, b = randi(ns, ns, 1); bs(i) = sum(ds(b)) / sum(dn(b)); end
R.d21ci = prctile(bs, [2.5 97.5]);
mk = extractBefore(uk, "_"); R.d21M = [sum(ds(mk == "N")) / sum(dn(mk == "N")), sum(ds(mk == "F")) / sum(dn(mk == "F"))];
% RF fully off the animals (no spill possible)
off = T.fT == 0 & T.fD == 0; so = sid(off);
if nnz(off) > 100
    dso = accumarray(so, w(off) .* (e2(off, 2) - e2(off, 3)), [ns 1]); dno = accumarray(so, w(off) .* v(off) .^ 2, [ns 1]);
    u = find(dno > 0); R.d21off = sum(dso) / sum(dno);
    for i = 1:NBOOT, b = u(randi(numel(u), numel(u), 1)); bs(i) = sum(dso(b)) / sum(dno(b)); end
    R.d21offci = prctile(bs, [2.5 97.5]); R.noff = nnz(off);
else, R.d21off = NaN; R.d21offci = [NaN NaN]; R.noff = nnz(off);
end
% full-data fits
all_ = true(numel(v), 1);
[~, ~, R.L] = gridfit(@(L) [X0 S1(L)], LGRID, v, w, all_); R.p1 = wlsp([X0 S1(R.L)], v, w);
[~, ~, R.k] = gridfit(@(kk) [X0 S2(kk)], KGRID, v, w, all_); R.p2 = wlsp([X0 S2(R.k)], v, w);
[R.L3, R.k3] = gridfit2(X0, S1, S2, LGRID, KGRID, v, w, all_); R.p3 = wlsp([X0 S1(R.L3) S2(R.k3)], v, w);
end

function [est, ci, nc] = blocking(T, NB, offOnly)
% open-side minus gap-side modulation at matched (dT, dD): cell fixed effects
% (dT 0.5 deg x dD 1 deg x monkey x dataset), spill covariate, site-weighted; bootstrap over sites
if offOnly, T = T(T.fT == 0 & T.fD == 0, :); end
[~, ~, bT] = histcounts(T.dT, 0:0.5:4); [~, ~, bD] = histcounts(T.dD, 0:1:16);
ok = bT > 0 & bD > 0; T = T(ok, :); cid = findgroups(bT(ok), bD(ok), T.M, T.k);   % cells within monkey x dataset
op = double(T.side == 2);
both = accumarray(cid, op, [], @max) & ~accumarray(cid, op, [], @min);
keep = both(cid); T = T(keep, :); cid = cid(keep); op = op(keep); nc = height(T);
est = NaN; ci = [NaN NaN];
if nc < 200 || numel(unique(op)) < 2, return; end
[~, ~, cid] = unique(cid);
key = T.M + "_" + string(T.ch); [uk, ~, sid] = unique(key); ns = numel(uk);
w0 = 1 ./ accumarray(sid, 1); w0 = w0(sid);
X0 = T.fT - T.fD; v = T.v;
est = fe_fit(cid, v, op, X0, w0);
bs = nan(NB, 1);
for i = 1:NB
    c = accumarray(randi(ns, ns, 1), 1, [ns 1]); bs(i) = fe_fit(cid, v, op, X0, w0 .* c(sid));
end
ci = prctile(bs, [2.5 97.5]);
end

function b = fe_fit(cid, v, op, X0, w)
sW = accumarray(cid, w); sW(sW == 0) = 1;
dm = @(x) x - sel(accumarray(cid, w .* x) ./ sW, cid);
X = dm(op); if any(X0), X = [X dm(X0)]; end
y = dm(v);
p = wlsp(X, y, w); b = p(1);
end

function y = sel(x, i)
y = x(i);
end

function [sse, p] = wls(X, y, w)
p = wlsp(X, y, w); sse = sum(w .* (y - X * p) .^ 2);
end
function p = wlsp(X, y, w)
sw = sqrt(w); p = (X .* sw) \ (y .* sw);
end
function [sse, p, best] = gridfit(Xf, grid, v, w, tr)
sse = inf; p = []; best = NaN;
for g = grid
    X = Xf(g); [e, pp] = wls(X(tr, :), v(tr), w(tr));
    if e < sse, sse = e; p = pp; best = g; end
end
end
function [Lb, kb] = gridfit2(X0, S1, S2, LG, KG, v, w, tr)
sse = inf; Lb = NaN; kb = NaN;
A = cell(numel(LG), 1); for i = 1:numel(LG), a = S1(LG(i)); A{i} = a(tr); end
for j = 1:numel(KG)
    b = S2(KG(j)); b = b(tr);
    for i = 1:numel(LG)
        e = wls([X0(tr) A{i} b], v(tr), w(tr));
        if e < sse, sse = e; Lb = LG(i); kb = KG(j); end
    end
end
end

function [mu, lo, hi] = prof(M, ch, v, x, E, NB)
nb = numel(E) - 1; mu = nan(1, nb); lo = mu; hi = mu;
[~, ~, b] = histcounts(x, E);
for i = 1:nb
    g = b == i; if nnz(g) < 20, continue; end
    [mu(i), lo(i), hi(i)] = site_boot(table(M(g), ch(g), v(g), 'VariableNames', {'M', 'ch', 'v'}), NB);
end
end

function [mu, lo, hi, ns] = site_boot(T, NB)
% N+F = mean of the monkeys; site = monkey x channel mean; bootstrap over sites within monkey
mu = NaN; lo = NaN; hi = NaN; ns = 0;
if isempty(T), return; end
key = string(T.M) + "_" + string(T.ch);
[uk, ~, g] = unique(key); sm = accumarray(g, T.v, [], @mean); mk = extractBefore(uk, "_");
ns = numel(uk); if ns < 5, return; end
v = {sm(mk == "N"), sm(mk == "F")}; v = v(cellfun(@numel, v) >= 3);
if isempty(v), return; end
mu = mean(cellfun(@mean, v));
if NB == 0, return; end
bs = zeros(NB, 1);
for i = 1:NB, bs(i) = mean(cellfun(@(x) mean(x(randi(numel(x), numel(x), 1))), v)); end
lo = prctile(bs, 2.5); hi = prctile(bs, 97.5);
end

function band(ax, x, mu, lo, hi, col, ls)
ok = isfinite(mu);
if ~any(ok), return; end
if any(ok & isfinite(lo))
    k = ok & isfinite(lo);
    fill(ax, [x(k) fliplr(x(k))], [lo(k) fliplr(hi(k))], col, 'EdgeColor', 'none', 'FaceAlpha', 0.15);
end
plot(ax, x(ok), mu(ok), ls, 'Color', col, 'LineWidth', 1.5);
end

function fmt(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 7, 'LineWidth', 0.5);
end

function L = chord_len(z, q, poly)
% length (px) of the run inside poly starting at outline point q and continuing away from z
dr = (q - z) ./ abs(q - z); st = 1:2:1201;
P = q + dr .* st;
in = reshape(inpolygon(real(P(:)), imag(P(:)), real(poly), imag(poly)), size(P));
L = 2 * sum(cumprod(double(in), 2), 2);
end

function [d, q] = near_poly(p, poly)
% distance from points p to the polygon outline, and the nearest outline point
a = poly(:); b = a([2:end 1]); ab = b - a; L2 = abs(ab) .^ 2; L2(L2 == 0) = eps;
d = inf(numel(p), 1); q = complex(nan(numel(p), 1));
for s = 1:numel(a)
    t = real((p - a(s)) .* conj(ab(s))) / L2(s); t = min(max(t, 0), 1);
    c = a(s) + t * ab(s); dd = abs(p - c); u = dd < d;
    d(u) = dd(u); q(u) = c(u);
end
end
