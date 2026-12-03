% crossday_check_F.m
% Cross-validated check of the F V1 response-panel site selection: sites are selected
% on one recording day (late 300-500 ms A - D > 0, pooled over widths) and their
% A - D traces are taken from the other day; both directions are pooled (site x day
% units). Compared with the same selection made in-sample on the day-balanced data.
cfg = config_thick_F();
P = struct('MONKEY', 'F', 'N_GC', 2, 'MIN_ALONG_PX', 0, 'MIN_GAP_PX', round(cfg.pixPerDeg), ...
    'EXCLUDE_OVERLAP', true, 'FIT_TRANGE', [-200 500], 'MIN_PAIRS', 20, 'MIN_R2', 0.4, 'MIN_BOOT_OK', 0.5, ...
    'MIN_SITES', 5, 'SITE_SEL', 'sig', 'ONE_SIDED', true, 'pThresh', 0.5, 'N_BOOT', 10, 'SEED', 1, 'DO_RESP', true, ...
    'CLUSTER_P', 0.05, 'CLUSTER_ALPHA', 0.01, 'N_PERM', 1000, 'MIN_CLUSTER_BINS', 3, 'MIN_EFFECT', 0.02, ...
    'WITHIN_SITE', true, 'RF_MARGIN_DEG', 1.0, 'FALLBACK_ALL', false, 'SNR_THR', 0.1, 'RESP_SEL', 'all');
DY = cell(1, 2);
for d = 1:2, P.RESP_SUFFIX = sprintf('_day%d', d);  DY{d} = compute_tier_along('V1', P); end
tC = DY{1}.tC;  late = tC >= 300 & tC <= 500;
% per-site late A - D pooled over widths, per day
score = cell(1, 2);
for d = 1:2
    sc = containers.Map('KeyType', 'double', 'ValueType', 'any');
    for t = 1:3
        r = DY{d}.resp(t);  v = mean(r.siteTD(:, late), 2);
        for i = 1:numel(r.siteIdx), k = r.siteIdx(i); if isKey(sc, k), sc(k) = [sc(k) v(i)]; else, sc(k) = v(i); end, end
    end
    score{d} = sc;
end
fprintf('\nCross-day selection (select on day a, show day b):\n');
for t = 1:3
    X = [];
    for d = 1:2
        o = 3 - d;  r = DY{d}.resp(t);
        keep = false(numel(r.siteIdx), 1);
        for i = 1:numel(r.siteIdx)
            k = r.siteIdx(i);  if isKey(score{o}, k), keep(i) = mean(score{o}(k)) > 0; end
        end
        X = [X; r.siteTD(keep, :)]; %#ok<AGROW>
    end
    v = mean(X(:, late), 2);  vAll = [];
    for d = 1:2, vAll = [vAll; mean(DY{d}.resp(t).siteTD(:, late), 2)]; end %#ok<AGROW>
    fprintf('  tier %d: selected %d site-days: late A-D %.3f (t %.1f) | unselected all site-days %d: %.3f (t %.1f)\n', t, size(X, 1), ...
        mean(v), mean(v) / (std(v) / sqrt(numel(v))), numel(vAll), mean(vAll), mean(vAll) / (std(vAll) / sqrt(numel(vAll))));
end
