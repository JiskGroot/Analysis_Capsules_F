%% ms_fig25_imbalance_map.m
% Where in the visual field are the balanced and unbalanced AFA units?
%   a  RF centres of the 100 AFA units with a THINGS RF (stimulus coordinates, fixation at
%      0,0), coloured by coverage imbalance (target arm inside the RF when it faces the
%      unit's preferred direction minus when it faces away, deg of arm; afa_coverage_classes.m).
%      Red ring = balanced unit (|imbalance| <= 0.5 deg, used in the balanced-only AFA).
%      Faint grey: all monkey N stimuli, for scale.
%   b  |imbalance| against distance from fixation.
S = ms_style();
cfg0 = config();
D = load(fullfile(cfg0.resultsDir, 'attentional_field', 'pub', 'coverage_classes', 'coverage_classes.mat'));
C = D.C;  TOL = D.IMB_TOL;
PPD = struct('F', 38.05, 'N', 44.82);  mk = 'FN';
xy = nan(height(C), 2);
for m = 1:2
    RF = load(fullfile(cfg0.matDir, sprintf('THINGS_RF1s_%s.mat', mk(m))), 'all_centrex', 'all_centrey');
    k = find(C.monkey == m);
    xy(k, :) = [RF.all_centrex(C.chan(k)); RF.all_centrey(C.chan(k))]' / PPD.(mk(m));
end
bal = C.class == "balanced";
% all other IT sites with a THINGS RF (not in the AFA analysis), for comparison
xyOther = [];  mkOther = [];
for m = 1:2
    if m == 1, cfgM = config_figaro(); else, cfgM = config(); end
    B = load(fullfile(cfgM.matDir, sprintf('Attention_TargetSide_Tuning_IT_directiondelta_%s.mat', mk(m))), 'OUT').OUT;
    RF = load(fullfile(cfg0.matDir, sprintf('THINGS_RF1s_%s.mat', mk(m))), 'all_centrex', 'all_centrey', 'all_szx');
    chs = setdiff(B.RFrange(:), C.chan(C.monkey == m));
    v = [RF.all_centrex(chs); RF.all_centrey(chs)]' / PPD.(mk(m));  okRF = all(isfinite(v), 2) & isfinite(RF.all_szx(chs)') & RF.all_szx(chs)' > 0;
    xyOther = [xyOther; v(okRF, :)];  mkOther = [mkOther; m * ones(nnz(okRF), 1)]; %#ok<AGROW>
end
fprintf('other IT sites with an RF: %d (F %d, N %d); outside +/-5 deg: %d\n', size(xyOther, 1), nnz(mkOther == 1), nnz(mkOther == 2), nnz(any(abs(xyOther) > 5, 2)));
% N stimuli for scale
cfgN = config();
AC = load(fullfile(cfgN.matDir, 'Tall_IT_lines_N.mat'), 'ALLCOORDS').ALLCOORDS;  sn = fieldnames(AC);
cm = divmap(256);  cl = ceil(max(abs(C.imb))) * [-1 1];
colOf = @(v) cm(max(1, min(256, round((v - cl(1)) / diff(cl) * 255) + 1)), :);

f = figure('Units', 'centimeters', 'Position', [2 2 30 15], 'Color', 'w', 'Visible', 'off');
% a: map
ax = ms_axes(f, [0.05 0.16 0.42 0.67], S);
for k = 1:numel(sn)
    a = AC.(sn{k});  s0 = double(a.s(:))' / PPD.N;
    for e = {'t_fig', 't_back'}, p = double(a.(e{1})(:))' / PPD.N;  plot(ax, [s0(1) p(1)], [s0(2) p(2)], '-', 'Color', [0.93 0.93 0.93], 'LineWidth', 0.4); end
end
th = linspace(0, 2 * pi, 200);
for r = 1:4
    plot(ax, r * cos(th), r * sin(th), ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.6);
    text(ax, r * cosd(60), r * sind(60), sprintf('%d%s', r, char(176)), 'FontSize', 7, 'Color', [0.45 0.45 0.45], ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'BackgroundColor', 'w', 'Margin', 0.5);
end
mkSymO = {'s', 'o'};
plot(ax, 0, 0, 'k+', 'MarkerSize', 10, 'LineWidth', 1.4);
for m = 1:2, k = mkOther == m;
    scatter(ax, xyOther(k, 1), xyOther(k, 2), 22, [0.74 0.74 0.74], mkSymO{m}, 'filled', 'MarkerEdgeColor', 'none'); end
[~, ord] = sort(abs(C.imb));                                          % largest on top
mkSym = {'s', 'o'};
for i = ord'
    scatter(ax, xy(i, 1), xy(i, 2), 46, colOf(C.imb(i)), mkSym{C.monkey(i)}, 'filled', 'MarkerEdgeColor', [0.3 0.3 0.3], 'LineWidth', 0.4);
end
scatter(ax, xy(bal, 1), xy(bal, 2), 120, [0.85 0.10 0.10], 'o', 'LineWidth', 1.3);
lim = 5;  nOut = nnz(any(abs(xyOther) > lim, 2));
axis(ax, 'equal');  xlim(ax, [-lim lim]);  ylim(ax, [-lim lim]);
scatter(ax, -lim + 0.04 * 2 * lim, lim - 0.05 * 2 * lim, 16, [0.78 0.78 0.78], 'o', 'filled');
text(ax, -lim + 0.07 * 2 * lim, lim - 0.05 * 2 * lim, sprintf('other IT sites with an RF (n = %d; %d beyond %d%s)', size(xyOther, 1), nOut, lim, char(176)), 'FontSize', 8, 'Color', [0.45 0.45 0.45], 'VerticalAlignment', 'middle');
scatter(ax, -lim + 0.04 * 2 * lim, lim - 0.10 * 2 * lim, 60, [0.85 0.10 0.10], 'o', 'LineWidth', 1.2);
text(ax, -lim + 0.07 * 2 * lim, lim - 0.10 * 2 * lim, 'balanced AFA unit', 'FontSize', 8, 'Color', [0.85 0.10 0.10], 'VerticalAlignment', 'middle');
xlabel(ax, ['Horizontal (' char(176) ')']);  ylabel(ax, ['Vertical (' char(176) ')']);
title(ax, 'RF centres, coloured by coverage imbalance', 'FontSize', 10, 'FontWeight', 'normal');
colormap(ax, cm);  caxis(ax, cl);
cb = colorbar(ax, 'Position', [0.475 0.16 0.012 0.67]);
cb.Label.String = ['Imbalance: target in RF, faces pref. ' char(8722) ' away (' char(176) ')'];  cb.FontSize = 8;
ms_letter(f, ax, 'a', S, 0.035);

% b: |imbalance| vs eccentricity
ax = ms_axes(f, [0.62 0.16 0.34 0.67], S);
fill(ax, [0 6 6 0], [0 0 TOL TOL], [0.95 0.95 0.95], 'EdgeColor', 'none');
plot(ax, [0 6], [TOL TOL], '--', 'Color', [0.85 0.10 0.10], 'LineWidth', 0.9);
text(ax, 1.9, TOL + 0.06, sprintf('balanced: |imbalance| %s %.1f%s', char(8804), TOL, char(176)), 'Color', [0.85 0.10 0.10], ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'FontSize', 8);
for i = ord'
    scatter(ax, C.ecc(i), abs(C.imb(i)), 40, colOf(C.imb(i)), mkSym{C.monkey(i)}, 'filled', 'MarkerEdgeColor', [0.3 0.3 0.3], 'LineWidth', 0.4);
end
scatter(ax, C.ecc(bal), abs(C.imb(bal)), 105, [0.85 0.10 0.10], 'o', 'LineWidth', 1.3);
[rho, p] = corr(C.ecc, abs(C.imb), 'Type', 'Spearman');
xlim(ax, [0 ceil(max(C.ecc) + 0.3)]);  ylim(ax, [0 ceil(max(abs(C.imb)) * 1.1)]);
xlabel(ax, ['Distance of RF centre from fixation (' char(176) ')']);  ylabel(ax, ['|Imbalance| (' char(176) ' of target arm)']);
title(ax, sprintf('Imbalance grows with distance (%s = %+.2f, P %s)', char(961), rho, pfmt(p)), 'FontSize', 10, 'FontWeight', 'normal');
text(ax, 0.02, 0.98, sprintf('balanced (red ring): %d units, all within %.1f%s', nnz(bal), max(C.ecc(bal)), char(176)), 'Units', 'normalized', ...
    'VerticalAlignment', 'top', 'FontSize', 8.5, 'Color', [0.85 0.10 0.10]);
text(ax, 0.02, 0.91, sprintf('unbalanced: %d units, %.1f%s to %.1f%s', nnz(~bal), min(C.ecc(~bal)), char(176), max(C.ecc(~bal)), char(176)), ...
    'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 8.5, 'Color', S.ink);
scatter(ax, 0.04 * diff(xlim(ax)), 0.80 * diff(ylim(ax)), 40, [0.6 0.6 0.6], 'o', 'filled', 'MarkerEdgeColor', [0.3 0.3 0.3]);
text(ax, 0.07 * diff(xlim(ax)), 0.80 * diff(ylim(ax)), 'monkey N', 'FontSize', 8, 'VerticalAlignment', 'middle');
scatter(ax, 0.04 * diff(xlim(ax)), 0.74 * diff(ylim(ax)), 40, [0.6 0.6 0.6], 's', 'filled', 'MarkerEdgeColor', [0.3 0.3 0.3]);
text(ax, 0.07 * diff(xlim(ax)), 0.74 * diff(ylim(ax)), 'monkey F', 'FontSize', 8, 'VerticalAlignment', 'middle');
ms_letter(f, ax, 'b', S, 0.05);

ms_header(f, S, 'Coverage imbalance across the visual field', ...
    sprintf(['Balanced units (red rings) all have their RF within %.1f%s of fixation; further out the target is mostly in the RF in only one of the two conditions. ' ...
    'Near fixation both balanced and unbalanced units occur.'], max(C.ecc(bal)), char(176)));
annotation(f, 'textbox', [0.02 0.0 0.96 0.04], 'String', sprintf(['IT, lines, %d direction-tuned AFA units with a THINGS RF (circles N, squares F). Imbalance = mean over the AFA quartets ' ...
    '(target within 30%s of the preferred or opposite direction) of target-arm length inside the RF circle (radius 0.5 x THINGS size) when the target faces preferred minus away. ' ...
    'Blue = more when it faces away, brown = more when it faces preferred. a: grey dots = all other IT sites with a THINGS RF (not in the AFA); grey lines = all monkey N stimuli; dotted rings every 1%s.'], height(C), char(176), char(176)), ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 7.5, 'Color', S.grey, 'VerticalAlignment', 'bottom', 'Interpreter', 'none');
ms_save(f, S, 'Fig25_imbalance_map');  close(f);
fprintf('saved Fig25_imbalance_map; rho %.2f P %.2g\n', rho, p);

function cm = divmap(n)
% blue - light grey - brown (no red, so the red rings stand out)
h = n / 2;  t = linspace(0, 1, h)';  b = [0.13 0.35 0.72];  w = [0.95 0.95 0.95];  r = [0.60 0.38 0.08];
cm = [b + t .* (w - b); w + t .* (r - w)];
end
function s = pfmt(p)
if p < 1e-10, s = '< 1e-10'; elseif p < 1e-4, s = sprintf('= %.0e', p); else, s = sprintf('= %.3f', p); end
end
