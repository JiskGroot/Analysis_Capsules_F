%% afa_coverage_subsets_figure.m
% AFA with and without the units whose RF coverage is unbalanced (afa_coverage_classes.m,
% afa_coverage_subsets_run.m). Columns: all units with a THINGS RF / balanced coverage (RF
% near fixation) / unbalanced coverage (RF off-centre).
%   row 1  AFA profile, all units of the set (from pub_<tag>/AFA_pub_data.mat; 95% unit
%          bootstrap CIs as in the AFA figure)
%   row 2  per-unit summaries (same quartets, late window, z, centred per unit):
%          step  = mean activity target faces preferred - target faces away
%          rise  = slope of activity along the preferred axis with one line through both
%                  conditions (an attentional-field-like ramp), z per deg
%          object label = fraction of CV iterations labelled object-oriented (AIC, as the AFA)
S = ms_style();
cfg0 = config();  pubRoot = fullfile(cfg0.resultsDir, 'attentional_field');
tags = {'rf_all', 'cov_balanced', 'cov_offcentre'};
names = {'All units with an RF', 'Balanced coverage (RF near fixation)', 'Unbalanced coverage (RF off-centre)'};
C = load(fullfile(pubRoot, 'pub', 'coverage_classes', 'coverage_classes.mat'), 'C').C;
x_deg = 30;  timeBin = 3;  PPD = struct('F', 22.85, 'N', 25.86);
% ---- per-unit step and rise -------------------------------------------------------------
[stepU, riseU, mkU, chU] = deal([]);
for iMonkey = 1:2
    if iMonkey == 1, M = 'F';  cfg = config_figaro(); else, M = 'N';  cfg = config(); end
    ppd = PPD.(M);
    BASE = load(fullfile(cfg.matDir, sprintf('Attention_TargetSide_Tuning_IT_directiondelta_%s.mat', M)), 'OUT').OUT;
    FitLate = BASE.FitLate;  RFrange = BASE.RFrange(:);  nSites = numel(RFrange);
    prefAll = mod([FitLate.prefDeg].', 360);
    tallFile = fullfile(cfg.matDir, sprintf('Tall_IT_lines_%s.mat', M));
    AC = load(tallFile, 'ALLCOORDS').ALLCOORDS;
    sn = fieldnames(AC);  [~, o] = sort(cellfun(@(x) sscanf(x, 'stim_%d'), sn));  sn = sn(o);  nStim = numel(sn);
    tmid = zeros(nStim, 2);
    for k = 1:nStim, tmid(k, :) = 0.5 * (double(AC.(sn{k}).s(:))' + double(AC.(sn{k}).t_fig(:))'); end
    R3_full = load_capsules_struct_exclusion_aware(fullfile(cfg.matDir, sprintf('SNR_capsules_%s_d12.mat', M)), M, 'cfg', cfg);
    R3.meanAct = R3_full.meanAct(RFrange, :, :);  R3.meanSqAct = R3_full.meanSqAct(RFrange, :, :);
    if isvector(R3_full.nTrials), R3.nTrials = R3_full.nTrials(:);
    elseif ismatrix(R3_full.nTrials) && size(R3_full.nTrials, 1) >= max(RFrange), R3.nTrials = R3_full.nTrials(RFrange, :);
    else, R3.nTrials = R3_full.nTrials;
    end
    SNR = compute_snr_per_color_sites(R3, load(tallFile, 'Tall_IT').Tall_IT, (1:nSites).', 'Verbose', false);
    QT = BASE.QuartetTable;  ref = double(QT.stimRef(:));  td = double(QT.targetDirDeg(:));
    for i = 1:nSites
        ch = RFrange(i);
        if ~any(C.monkey == iMonkey & C.chan == ch), continue; end
        muS = SNR.muSpont(i);  sdS = SNR.sdSpont(i);
        act = (double(squeeze(R3.meanAct(i, :, timeBin))).' - muS) / sdS;
        u = [cosd(prefAll(i)) sind(prefAll(i))];  proj = tmid * u' / ppd;
        [xp, xa, yp, ya] = deal([]);
        for q = 1:numel(ref)
            ang = mod(td(q) - prefAll(i) + 180, 360) - 180;
            pA = ref(q) + [0 4];  pB = ref(q) + 1 + [0 4];
            if abs(ang) <= x_deg, pp = pA; pa = pB; elseif abs(ang) >= 180 - x_deg, pp = pB; pa = pA; else, continue; end
            if any([pp pa] > nStim), continue; end
            a1 = mean(act(pp), 'omitnan');  a2 = mean(act(pa), 'omitnan');
            if ~isfinite(a1) || ~isfinite(a2), continue; end
            xp(end + 1) = mean(proj(pp));  xa(end + 1) = mean(proj(pa));  yp(end + 1) = a1;  ya(end + 1) = a2; %#ok<SAGROW>
        end
        pc = polyfit([xp xa], [yp ya], 1);
        stepU(end + 1, 1) = mean(yp) - mean(ya); %#ok<SAGROW>
        riseU(end + 1, 1) = pc(1);  mkU(end + 1, 1) = iMonkey;  chU(end + 1, 1) = ch; %#ok<SAGROW>
    end
end
[~, loc] = ismember([mkU chU], [C.monkey C.chan], 'rows');  cls = C.class(loc);
inSet = {true(size(mkU)), cls == "balanced", cls ~= "balanced"};
% object labels from each run
objF = cell(1, 3);  OUTS = cell(1, 3);
for s = 1:3
    D = load(fullfile(pubRoot, ['pub_' tags{s}], 'AFA_pub_data.mat'), 'OUTS');  OUTS{s} = D.OUTS.FN;
    Uu = load(fullfile(pubRoot, ['pub_' tags{s}], 'AFA_units.mat'), 'Units').Units;  objF{s} = Uu.objFrac;
end
fprintf('%-38s %4s %22s %24s %10s\n', 'set', 'n', 'step z [95% CI]', 'rise z/deg [95% CI]', 'object');
ST = struct();
for s = 1:3
    k = inSet{s};
    [ms, cs] = ms_bootmean(stepU(k), mkU(k), 5000);  [mr, cr] = ms_bootmean(riseU(k), mkU(k), 5000);
    ST(s).step = [ms cs'];  ST(s).rise = [mr cr'];  ST(s).pStep = signrank(stepU(k));  ST(s).pRise = signrank(riseU(k));
    ST(s).obj = mean(objF{s} > 0.5);  ST(s).n = nnz(k);  ST(s).posStep = nnz(stepU(k) > 0);
    fprintf('%-38s %4d %+.3f [%+.3f %+.3f] P %.1g  %+.4f [%+.4f %+.4f] P %.2g  %3.0f%% obj\n', names{s}, nnz(k), ms, cs, ST(s).pStep, ...
        mr, cr, ST(s).pRise, 100 * ST(s).obj);
end
kb = inSet{2};  ko = inSet{3};
fprintf('balanced vs off-centre: step P %.3g, rise P %.3g (rank sum)\n', ranksum(stepU(kb), stepU(ko)), ranksum(riseU(kb), riseU(ko)));

%% ---- figure ------------------------------------------------------------------------------
cPref = [0.10 0.10 0.10];  cAnti = [140 140 140] / 255;  cCls = {[0.35 0.35 0.35], [0.13 0.55 0.30], [0.80 0.33 0.12]};
f = figure('Units', 'centimeters', 'Position', [2 2 30 19], 'Color', 'w', 'Visible', 'off');
allY = [];  for s = 1:3, allY = [allY OUTS{s}.all.ciP(:)' OUTS{s}.all.ciA(:)']; end %#ok<AGROW>
yl = [floor(min(allY) * 10) / 10 - 0.05, ceil(max(allY) * 10) / 10 + 0.05];
for s = 1:3
    P = OUTS{s}.all;
    ax = ms_axes(f, [0.07 + (s - 1) * 0.31, 0.52, 0.25, 0.32], S);
    plot(ax, [0 0], yl, '-', 'Color', S.light);  plot(ax, [-4 4], [0 0], '-', 'Color', S.light);
    errbar(ax, P.xA, P.yA, P.ciA, cAnti, false);  errbar(ax, P.xP, P.yP, P.ciP, cPref, true);
    xlim(ax, [-4 4]);  ylim(ax, yl);  set(ax, 'XTick', -3:3);
    xlabel(ax, ['Target-arm position along preferred axis (' char(176) ')']);
    if s == 1, ylabel(ax, 'IT activity (z, unit-centred)'); end
    title(ax, {names{s}, sprintf('n = %d (F %d, N %d)', P.n, OUTS{s}.nF, OUTS{s}.nN)}, 'FontSize', 9.5, 'FontWeight', 'normal', 'Color', cCls{s});
    text(ax, 0.97, 0.12, 'target faces pref.', 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 8, 'Color', cPref);
    text(ax, 0.97, 0.04, 'target faces away', 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 8, 'Color', cAnti);
    ms_letter(f, ax, char('a' + s - 1), S, 0.045);
end
% row 2: step, rise, object fraction
vals = {stepU, riseU};  ylab = {'Step (z): faces pref. − away', ['Rise along pref. axis (z / ' char(176) ')']};
ttl2 = {'Object step', 'Field-like rise (one line through both)'};
for m = 1:2
    ax = ms_axes(f, [0.07 + (m - 1) * 0.31, 0.09, 0.25, 0.29], S);
    plot(ax, [0.5 3.5], [0 0], '-', 'Color', S.light);
    for s = 1:3
        v = vals{m}(inSet{s});  xj = s + 0.25 * (rand(RandStream('mt19937ar', 'Seed', s), numel(v), 1) - 0.5);
        scatter(ax, xj, v, 10, cCls{s}, 'filled', 'MarkerFaceAlpha', 0.35);
        if m == 1, e = ST(s).step; pp = ST(s).pStep; else, e = ST(s).rise; pp = ST(s).pRise; end
        plot(ax, [s s], e(2:3), '-', 'Color', S.ink, 'LineWidth', 1.6);
        plot(ax, s, e(1), 'o', 'MarkerSize', 7, 'MarkerFaceColor', cCls{s}, 'MarkerEdgeColor', S.ink);
        yt = max(vals{m}) * 1.02;
        text(ax, s, yt, sprintf('%+.3f\n%s', e(1), stars(pp)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 7.5);
    end
    yv = vals{m};  ylim(ax, [min(yv) - 0.05 * range(yv), max(yv) + 0.25 * range(yv)]);
    xlim(ax, [0.5 3.5]);  set(ax, 'XTick', 1:3, 'XTickLabel', {'all', 'balanced', 'unbalanced'});
    ylabel(ax, ylab{m});  title(ax, ttl2{m}, 'FontSize', 9, 'FontWeight', 'normal');
    ms_letter(f, ax, char('d' + m - 1), S, 0.045);
end
ax = ms_axes(f, [0.69 0.09 0.25 0.29], S);
for s = 1:3, bar(ax, s, 100 * ST(s).obj, 0.6, 'FaceColor', cCls{s}, 'EdgeColor', 'none');
    text(ax, s, 100 * ST(s).obj + 2, sprintf('%.0f%%', 100 * ST(s).obj), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8); end
xlim(ax, [0.5 3.5]);  ylim(ax, [0 100]);  set(ax, 'XTick', 1:3, 'XTickLabel', {'all', 'balanced', 'unbalanced'});
ylabel(ax, 'Units labelled object-oriented (%)');  title(ax, 'AFA label (AIC, >50% of CV runs)', 'FontSize', 9, 'FontWeight', 'normal');
ms_letter(f, ax, 'f', S, 0.045);
ms_header(f, S, 'AFA with only the units whose RF coverage is balanced', ...
    sprintf(['Balanced units (n = %d, RFs within %.1f%s of fixation): step %+.2f z (P = %s), rise %+.3f z/%s (P = %s). ' ...
    'Unbalanced units (n = %d): step %+.2f z, rise %+.3f z/%s.'], ST(2).n, max(C.ecc(C.class == "balanced")), char(176), ST(2).step(1), pfmt(ST(2).pStep), ...
    ST(2).rise(1), char(176), pfmt(ST(2).pRise), ST(3).n, ST(3).step(1), ST(3).rise(1), char(176)));
annotation(f, 'textbox', [0.02 0.0 0.96 0.035], 'String', sprintf(['IT, lines, direction-tuned units with a THINGS RF. Balanced = target arm equally often in the RF ' ...
    'when it faces preferred vs away in the AFA quartets (|difference| <= %.1f%s of arm inside a circle of 0.5 x THINGS size). a-c: AFA profiles (afa_pub_figure.m on each subset), ' ...
    '95%% unit bootstrap within monkey. d, e: per-unit values, mean and 95%% unit bootstrap; P: signed rank vs 0.'], 0.5, char(176)), ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
outDir = fullfile(pubRoot, 'pub', 'coverage_classes');
S2 = S;  S2.outDir = outDir;  ms_save(f, S2, 'AFA_coverage_subsets');  close(f);
fprintf('saved %s\n', fullfile(outDir, 'AFA_coverage_subsets'));

function errbar(ax, x, y, ci, col, filled)
v = isfinite(x) & isfinite(y);  x = x(v);  y = y(v);  ci = ci(:, v);
for i = 1:numel(x), plot(ax, [x(i) x(i)], ci(:, i), '-', 'Color', col, 'LineWidth', 0.9); end
plot(ax, x, y, '-', 'Color', col, 'LineWidth', 1.3);
if filled, fc = col; else, fc = 'w'; end
plot(ax, x, y, 'o', 'MarkerSize', 5, 'MarkerFaceColor', fc, 'MarkerEdgeColor', col, 'LineWidth', 0.9);
end
function s = stars(p)
if p < 0.001, s = '***'; elseif p < 0.01, s = '**'; elseif p < 0.05, s = '*'; else, s = 'n.s.'; end
end
function s = pfmt(p)
if p < 1e-4, s = sprintf('%.0e', p); else, s = sprintf('%.3f', p); end
end
