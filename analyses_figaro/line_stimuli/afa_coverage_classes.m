%% afa_coverage_classes.m
% Classify the AFA units (IT, lines, direction-tuned, with a THINGS RF) by how balanced
% their RF coverage is in the AFA quartets (target direction within +/-30 deg of the unit's
% preferred or opposite direction; same quartets as afa_pub_figure.m).
%   coverage   target-arm length inside the RF circle (THINGS centre, radius RF_R x size)
%   imb        mean over the unit's AFA quartets of coverage(target faces pref.) -
%              coverage(target faces away), in deg of arm. The two conditions are the same
%              image with the arms swapped, so imb = 0 means the target is equally often
%              inside the RF in both conditions.
%   R          coverage bias over all quartets and facing directions (ms_fig23; 0 = no
%              direction dependence)
%   ecc        RF eccentricity (deg)
% Class 'balanced' = |imb| <= IMB_TOL deg; 'biased' = imb > IMB_TOL (target more in the RF
% when it faces preferred); 'reversed' = imb < -IMB_TOL.
% Output: <resultsDir>/attentional_field/pub/coverage_classes/coverage_classes.mat (table C)
%         + coverage_classes.txt
if ~exist('RF_R', 'var'), RF_R = 0.5; end
if ~exist('IMB_TOL', 'var'), IMB_TOL = 0.5; end
x_deg = 30;  PPD = struct('F', 22.85, 'N', 25.86);
cfg0 = config();
rows = {};
for iMonkey = 1:2
    if iMonkey == 1, M = 'F';  cfg = config_figaro(); else, M = 'N';  cfg = config(); end
    ppd = PPD.(M);
    BASE = load(fullfile(cfg.matDir, sprintf('Attention_TargetSide_Tuning_IT_directiondelta_%s.mat', M)), 'OUT').OUT;
    FitLate = BASE.FitLate;  RFrange = BASE.RFrange(:);
    pv = [FitLate.pValueApprox].';  prefAll = mod([FitLate.prefDeg].', 360);
    AC = load(fullfile(cfg.matDir, sprintf('Tall_IT_lines_%s.mat', M)), 'ALLCOORDS').ALLCOORDS;
    sn = fieldnames(AC);  [~, o] = sort(cellfun(@(x) sscanf(x, 'stim_%d'), sn));  sn = sn(o);  nStim = numel(sn);
    G = zeros(nStim, 6);
    for k = 1:nStim, a = AC.(sn{k});  G(k, :) = double([a.s(:)' a.t_fig(:)' a.t_back(:)']) / ppd; end
    QT = BASE.QuartetTable;  ref = double(QT.stimRef(:));  td = mod(double(QT.targetDirDeg(:)), 360);
    ok = ref + 1 <= nStim;  ref = ref(ok);  td = td(ok);
    RF = load(fullfile(cfg0.matDir, sprintf('THINGS_RF1s_%s.mat', M)), 'all_centrex', 'all_centrey', 'all_szx');
    for i = find(isfinite(pv) & pv < 0.05)'
        ch = RFrange(i);  rf = [RF.all_centrex(ch), RF.all_centrey(ch)] / ppd;  r = RF_R * RF.all_szx(ch) / ppd;
        if ~(all(isfinite(rf)) && isfinite(r) && r > 0), continue; end
        c1 = arrayfun(@(q) seg_in_circle(G(ref(q), 1:2), G(ref(q), 3:4), rf, r), (1:numel(ref))');   % target = arm of display ref
        c2 = arrayfun(@(q) seg_in_circle(G(ref(q), 1:2), G(ref(q), 5:6), rf, r), (1:numel(ref))');   % target = other arm (display ref+1)
        z = sum(c1 .* exp(1i * deg2rad(td))) + sum(c2 .* exp(1i * deg2rad(td + 180)));
        Rb = abs(z) / max(sum(c1 + c2), eps);
        ang = mod(td - prefAll(i) + 180, 360) - 180;
        toP = abs(ang) <= x_deg;  toA = abs(ang) >= 180 - x_deg;
        covP = [c1(toP); c2(toA)];  covA = [c2(toP); c1(toA)];
        if numel(covP) < 4, continue; end
        rows(end + 1, :) = {iMonkey, ch, prefAll(i), norm(rf), r, Rb, mean(covP), mean(covA), mean(covP) - mean(covA), numel(covP)}; %#ok<SAGROW>
    end
end
C = cell2table(rows, 'VariableNames', {'monkey', 'chan', 'prefDeg', 'ecc', 'rfRad', 'R', 'covPref', 'covAway', 'imb', 'nQuart'});
C.class = repmat("balanced", height(C), 1);  C.class(C.imb > IMB_TOL) = "biased";  C.class(C.imb < -IMB_TOL) = "reversed";
outDir = fullfile(cfg0.resultsDir, 'attentional_field', 'pub', 'coverage_classes');
if ~exist(outDir, 'dir'), mkdir(outDir); end
save(fullfile(outDir, 'coverage_classes.mat'), 'C', 'RF_R', 'IMB_TOL', 'x_deg');
fid = fopen(fullfile(outDir, 'coverage_classes.txt'), 'w');
for out = [1 fid]
    fprintf(out, 'AFA units with a THINGS RF: %d (F %d, N %d); RF circle radius %g x THINGS size; balanced = |imb| <= %.1f deg\n', ...
        height(C), nnz(C.monkey == 1), nnz(C.monkey == 2), RF_R, IMB_TOL);
    for cl = ["balanced", "biased", "reversed"]
        k = C.class == cl;
        fprintf(out, '  %-9s %3d (F %2d, N %2d): ecc median %.1f deg [%.1f-%.1f], imb median %+.2f deg, R median %.2f\n', cl, nnz(k), ...
            nnz(k & C.monkey == 1), nnz(k & C.monkey == 2), median(C.ecc(k)), min(C.ecc(k)), max(C.ecc(k)), median(C.imb(k)), median(C.R(k)));
    end
    for tol = [0.25 0.5 1]
        fprintf(out, '  |imb| <= %.2f deg: %d balanced\n', tol, nnz(abs(C.imb) <= tol));
    end
    for e = [1 2 3]
        k = C.ecc <= e;  fprintf(out, '  ecc <= %d deg: %d units, of which %d balanced; imb median %+.2f\n', e, nnz(k), nnz(k & C.class == "balanced"), median(C.imb(k)));
    end
    [rho, p] = corr(C.ecc, abs(C.imb), 'Type', 'Spearman');
    fprintf(out, '  |imb| vs eccentricity: rho %+.2f, P %.2g\n', rho, p);
end
fclose(fid);

function L = seg_in_circle(p0, p1, c, r)
d = p1 - p0;  f0 = p0 - c;  a = d * d';  b = 2 * f0 * d';  cc = f0 * f0' - r ^ 2;  disc = b ^ 2 - 4 * a * cc;
if a == 0 || disc <= 0, L = 0; return; end
t = min(max(sort([(-b - sqrt(disc)) (-b + sqrt(disc))] / (2 * a)), 0), 1);  L = max(t(2) - t(1), 0) * sqrt(a);
end
