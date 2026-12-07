%% it_array_map_N.m
% Monkey N: per-array RF / latency profile against the real array position
% on cortex. Positions = centres of the labelled array squares in the
% surgery photo of the Blackrock sheet (data/Nilson/SN 11388-000003 Data.xlsx,
% sheet 'Post-surgery'; copied to results/dataset_pooling/it_profile/
% N_array_map_photo.png). Regions from the same sheet:
%   A1-2 V1/V2, A3-8 V1, A9 A10 A12 IT/V4, A11 V4, A13-16 IT.
% Cortical distance = photo distance (px) from the centre of A11 (the only
% array labelled pure V4); the array squares are ~110 px wide.
% Needs it_profile.mat (it_array_profile.m).
% Output: results/dataset_pooling/it_profile/it_map_N.png

ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
FIG = [ROOT 'results\dataset_pooling\it_profile'];
L = load(fullfile(FIG, 'it_profile.mat')); P = L.PROF.N; SNR_TH = L.SNR_TH;
POS = [795 457; 945 574; 952 388; 793 326; 903 294; 716 238; 812 192; 643 121; ...
       825 738; 750 608; 622 508; 620 684; 665 832; 815 912; 700 1013; 672 1145];
REG = {'V1/V2','V1/V2','V1','V1','V1','V1','V1','V1','IT/V4','IT/V4','V4','IT/V4','IT','IT','IT','IT'};
img = imread(fullfile(FIG, 'N_array_map_photo.png'));
set(groot, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');

arrs = 9:16;
d = abs((POS(arrs, 1) - POS(11, 1)) + 1i * (POS(arrs, 2) - POS(11, 2)));
good = P.snr >= SNR_TH;
R = table();
for k = 1:numel(arrs)
    a = arrs(k);
    sRF = P.arr == a & P.rfok;                       % RF fits (THINGS), any shapes SNR
    sG = sRF & good;                                 % RF fits on sites with shapes SNR >= TH
    sL = P.arr == a & good;
    row = P.A(P.A.array == a, :);
    if isempty(row), al = NaN; ac = [NaN NaN]; att = NaN; else, al = row.attLat; ac = row.attLatCI; att = row.attLate; end
    R = [R; table(a, string(REG{a}), d(k), sum(sRF), median(P.sz(sRF)), median(abs(P.c(sRF))), sum(sG), median(P.sz(sG)), ...
        median(abs(P.c(sG))), median(P.lat(sL), 'omitnan'), att, al, ac, ...
        'VariableNames', {'array', 'region', 'distA11px', 'nRFall', 'sizeAll', 'eccAll', 'nRFgood', 'sizeGood', 'eccGood', ...
        'onsetLat', 'attLate', 'attLat', 'attLatCI'})]; %#ok<AGROW>
end
disp(R);
% site-level: RF size vs cortical distance, IT/V4 + IT arrays (9-16 except 11)
s = ismember(P.arr, setdiff(arrs, 11)) & P.rfok;
dd = zeros(1024, 1); for k = 1:numel(arrs), dd(P.arr == arrs(k)) = d(k); end
[r1, p1] = corr(dd(s), P.sz(s), 'type', 'Spearman');
[r2, p2] = corr(dd(s), abs(P.c(s)), 'type', 'Spearman');
sg = s & good & isfinite(P.lat);
[r3, p3] = corr(dd(sg), P.lat(sg), 'type', 'Spearman');
fprintf('sites on arrays 9,10,12-16: RF size vs distance rho %.2f (P %.2g, n %d); ecc rho %.2f (P %.2g); onset (SNR>=%g) rho %.2f (P %.2g, n %d)\n', ...
    r1, p1, sum(s), r2, p2, SNR_TH, r3, p3, sum(sg));
save(fullfile(FIG, 'it_map_N.mat'), 'R', 'POS', 'REG');

%% figure
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 18 9], 'Visible', 'off', ...
    'DefaultAxesFontSize', 7, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
ax = axes(fig, 'Units', 'normalized', 'Position', [0.01 0.06 0.30 0.86]);
image(ax, img); axis(ax, 'image', 'off'); hold(ax, 'on');
title(ax, 'Array positions (surgery photo)', 'FontWeight', 'normal', 'FontSize', 7);
VAR = {'sizeAll', 'RF size (deg)'; 'eccAll', 'RF eccentricity (deg)'; 'onsetLat', 'Visual onset (ms)'; 'attLat', 'Attention latency (ms)'};
pos = [0.40 0.58; 0.72 0.58; 0.40 0.10; 0.72 0.10];
reg = R.region; col = repmat([0.85 0.40 0.10], height(R), 1);
col(reg == "IT/V4", :) = repmat([0.15 0.70 0.30], sum(reg == "IT/V4"), 1); col(reg == "V4", :) = repmat([0.10 0.55 0.95], sum(reg == "V4"), 1);
for v = 1:4
    ax = axes(fig, 'Units', 'normalized', 'Position', [pos(v, :) 0.25 0.33]); hold(ax, 'on');
    y = R.(VAR{v, 1}); x = R.distA11px / 110;
    if v == 4
        ok = isfinite(y);
        errorbar(ax, x(ok), y(ok), y(ok) - R.attLatCI(ok, 1), R.attLatCI(ok, 2) - y(ok), 'k', 'LineStyle', 'none', 'CapSize', 2);
    end
    scatter(ax, x, y, 28, col, 'filled');
    text(ax, x, y, "  " + string(R.array), 'FontSize', 6);
    ylabel(ax, VAR{v, 2}); if v >= 3, xlabel(ax, 'Distance from V4 array A11 (array widths)'); end
    xlim(ax, [-0.3 6.3]);
end
annotation(fig, 'textbox', [0.36 0.93 0.62 0.06], 'EdgeColor', 'none', 'FontSize', 7, 'String', ...
    sprintf('Monkey N, arrays 9-16 (blue V4, green IT/V4, orange IT). RF: THINGS fits, all sites; latencies: shapes SNR >= %g', SNR_TH));
exportgraphics(fig, fullfile(FIG, 'it_map_N.png'), 'Resolution', 220); close(fig);
