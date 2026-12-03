% explore_norm_F.m
% Monkey F V1 response panels: does a different per-site normalization (peak / z /
% raw) or a per-stimulus pre-stimulus baseline give a clearer attended - distractor
% difference? Site inclusion as in width_resp_cache.m (SNR >= 0.1, RF margin 1 deg).
% Per variant and width: n sites, late (300-500 ms) A - D t across sites, early
% (150-300 ms) t, pre-stimulus (-100..0) t, cluster onset.
% Output: results_thick_F/main_width_figure/explore_norm_F.txt / .mat
cfg = config_thick_F();
if ~exist('snrs', 'var'), snrs = 0.1; end
if ~exist('TAG', 'var'), TAG = ''; end
norms = {'peak', 'z', 'raw'};  bases = [false true];  sels = {'all', 0.05; 'sig', 0.5};
P0 = struct('MONKEY', 'F', 'N_GC', 2, 'MIN_ALONG_PX', 0, 'MIN_GAP_PX', round(cfg.pixPerDeg), ...
    'EXCLUDE_OVERLAP', true, 'FIT_TRANGE', [-200 500], 'MIN_PAIRS', 20, 'MIN_R2', 0.4, 'MIN_BOOT_OK', 0.5, ...
    'MIN_SITES', 5, 'SITE_SEL', 'sig', 'ONE_SIDED', true, 'N_BOOT', 10, 'SEED', 1, 'DO_RESP', true, ...
    'CLUSTER_P', 0.05, 'CLUSTER_ALPHA', 0.01, 'N_PERM', 1000, 'MIN_CLUSTER_BINS', 3, 'MIN_EFFECT', 0, ...
    'RESP_SUFFIX', '_daybal', 'WITHIN_SITE', true, 'RF_MARGIN_DEG', 1.0, 'FALLBACK_ALL', false);
outDir = fullfile(cfg.resultsDir, 'main_width_figure');
RES = struct([]);
for s = snrs
    for ni = 1:numel(norms)
        for b = bases
            for ki = 1:size(sels, 1)
                P = P0;  P.SNR_THR = s;  P.NORM = norms{ni};  P.STIM_BASE = b;  P.RESP_SEL = sels{ki, 1};  P.pThresh = sels{ki, 2};
                D = compute_tier_along('V1', P);
                r = struct('snr', s, 'norm', norms{ni}, 'base', b, 'sel', sels{ki, 1}, 'tC', D.tC, 'resp', D.resp);
                for t = 1:3
                    x = D.resp(t).siteTD;
                    w = {D.tC >= 300 & D.tC <= 500, D.tC >= 150 & D.tC < 300, D.tC >= -100 & D.tC <= 0};
                    for k = 1:3, v = mean(x(:, w{k}), 2);  r.tw(t, k) = mean(v) / (std(v) / sqrt(numel(v))); end
                    i = find(D.resp(t).sigBin, 1);  if isempty(i), r.onset(t) = NaN; else, r.onset(t) = D.tC(i); end
                    r.n(t) = D.resp(t).nSite;
                end
                RES = [RES, r]; %#ok<AGROW>
            end
        end
    end
end
save(fullfile(outDir, ['explore_norm_F' TAG '.mat']), 'RES');
fid = fopen(fullfile(outDir, ['explore_norm_F' TAG '.txt']), 'w');
for f = [1 fid]
    fprintf(f, 'F V1: normalization x stimulus baseline x selection (t across sites of A - D; thin / medium / thick)\n');
    fprintf(f, '%-4s %-5s %-4s %-4s | %-14s | %-20s | %-20s | %-20s | %s\n', 'SNR', 'norm', 'base', 'sel', 'n', 'late t (300-500)', 'early t (150-300)', 'pre t (-100-0)', 'cluster onset');
    for r = RES
        fprintf(f, '%-4.2g %-5s %-4d %-4s | %4d %4d %4d | %5.1f %5.1f %5.1f    | %5.1f %5.1f %5.1f    | %5.1f %5.1f %5.1f    | %s\n', ...
            r.snr, r.norm, r.base, r.sel, r.n, r.tw(:, 1), r.tw(:, 2), r.tw(:, 3), mat2str(r.onset));
    end
end
fclose(fid);
