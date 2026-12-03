% explore_resp_sel.m
% Which site selection gives the clearest attended - distractor difference in the
% V1 response panels of Fig_width_main (b, e)? Scans SNR threshold x modulation
% selection (none / one-sided A > D at 300-500 ms, P < 0.05 / P < 0.01; pooled over
% widths, so the selection cannot favour a width) for monkey MONKEY (default 'F').
% Per variant and width: n sites, late (300-500 ms) A - D (mean, s.e.m. across
% sites, t), cluster onset. Output: results_thick[_F]/main_width_figure/explore_resp_sel_<M>.txt/.mat

if ~exist('MONKEY', 'var'), MONKEY = 'F'; end
if ~exist('AREA', 'var'), AREA = 'V1'; end
if MONKEY == 'F', cfg = config_thick_F(); else, cfg = config_thick(); end
if ~exist('snrs', 'var'), snrs = [0.1 0.2 0.3 0.5 0.7]; end
if ~exist('margins', 'var'), margins = 0.25; end
if ~exist('sels', 'var'), sels = {'all', 0.05; 'sig', 0.05; 'sig', 0.01}; end
if ~exist('TAG', 'var'), TAG = ''; end
P0 = struct('MONKEY', MONKEY, 'N_GC', 2, 'MIN_ALONG_PX', 0, 'MIN_GAP_PX', round(cfg.pixPerDeg), ...
    'EXCLUDE_OVERLAP', true, 'FIT_TRANGE', [-200 500], 'MIN_PAIRS', 20, 'MIN_R2', 0.4, 'MIN_BOOT_OK', 0.5, ...
    'MIN_SITES', 5, 'SITE_SEL', 'sig', 'ONE_SIDED', true, 'N_BOOT', 10, 'SEED', 1, 'DO_RESP', true, ...
    'CLUSTER_P', 0.05, 'CLUSTER_ALPHA', 0.01, 'N_PERM', 1000, 'MIN_CLUSTER_BINS', 3, 'MIN_EFFECT', 0.02, ...
    'RESP_SUFFIX', '_daybal', 'WITHIN_SITE', true, 'RF_MARGIN_DEG', 0.25, 'FALLBACK_ALL', false);
outDir = fullfile(cfg.resultsDir, 'main_width_figure');  if ~exist(outDir, 'dir'), mkdir(outDir); end
RES = struct([]);
for si = 1:numel(snrs)
  for mgi = 1:numel(margins)
    for ki = 1:size(sels, 1)
        P = P0;  P.SNR_THR = snrs(si);  P.RF_MARGIN_DEG = margins(mgi);  P.RESP_SEL = sels{ki, 1};  P.pThresh = sels{ki, 2};
        D = compute_tier_along(AREA, P);
        r = struct('snr', snrs(si), 'margin', margins(mgi), 'sel', sels{ki, 1}, 'p', sels{ki, 2}, 'tC', D.tC, 'resp', D.resp);
        late = D.tC >= 300 & D.tC <= 500;
        for t = 1:3
            x = D.resp(t);
            v = mean(x.siteTD(:, late), 2);          % per-site late A - D
            r.lateTD(t) = mean(v);  r.lateSem(t) = std(v) / sqrt(numel(v));
            r.lateRel(t) = r.lateTD(t) / mean(x.muD(late));
            i = find(x.sigBin, 1);  if isempty(i), r.onset(t) = NaN; else, r.onset(t) = D.tC(i); end
            r.n(t) = x.nSite;  r.sigFrac(t) = mean(x.sigBin(D.tC > 0));
        end
        RES = [RES, r]; %#ok<AGROW>
    end
  end
end
save(fullfile(outDir, sprintf('explore_resp_sel_%s_%s%s.mat', MONKEY, AREA, TAG)), 'RES');
fid = fopen(fullfile(outDir, sprintf('explore_resp_sel_%s_%s%s.txt', MONKEY, AREA, TAG)), 'w');
for f = [1 fid]
    fprintf(f, '%s %s response panels: SNR x site selection (late = 300-500 ms, A - D in normalized units)\n', MONKEY, AREA);
    fprintf(f, '%-5s %-5s %-10s | %-28s | %-30s | %-22s | %s\n', 'SNR', 'marg', 'sel', 'n sites thin/med/thick', 'late A-D (t)', 'A-D / D late (%)', 'cluster onset (ms), frac sig bins');
    for r = RES
        if strcmp(r.sel, 'all'), s = 'all resp'; else, s = sprintf('P<%.2g', r.p); end
        fprintf(f, '%-5.2g %-5.2g %-10s | %4d %4d %4d                | %.3f(%.1f) %.3f(%.1f) %.3f(%.1f) | %5.1f %5.1f %5.1f      | %s  [%.2f %.2f %.2f]\n', ...
            r.snr, r.margin, s, r.n, [r.lateTD; r.lateTD ./ r.lateSem], 100 * r.lateRel, mat2str(r.onset), r.sigFrac);
    end
end
fclose(fid);
