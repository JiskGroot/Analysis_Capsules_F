% explore_yield.m
% Pre-defined variants to raise the number of usable site x stimulus pairs and
% modulated sites (monkey F's V1 in particular), all with day-balanced responses
% and within-site latencies. 200 bootstraps each (final figures use 1000).
%   base     : RF centre inside the arm (current rule)
%   m025     : RF-overlap inclusion, centre within width/2 + 0.25 deg of the axis
%   m050     : same with 0.5 deg
%   all      : no per-site modulation test (all visually responsive sites)
%   m025all  : 0.25 deg margin + all responsive sites
% Output: results_thick*/nature_explore_yield_<M>.txt
if ~exist('MONKEY', 'var'), MONKEY = 'F'; end
if strcmpi(MONKEY, 'F'), cfg = config_thick_F(); else, cfg = config_thick(); end
P0 = struct('MONKEY', upper(MONKEY), 'N_GC', 4, 'MIN_ALONG_PX', 0, 'MIN_GAP_PX', round(cfg.pixPerDeg), ...
    'SNR_THR', 0.7, 'EXCLUDE_OVERLAP', true, 'FIT_TRANGE', [-200 500], 'MIN_PAIRS', 20, 'MIN_R2', 0.4, ...
    'MIN_BOOT_OK', 0.5, 'MIN_SITES', 5, 'SITE_SEL', 'sig', 'ONE_SIDED', true, 'pThresh', 0.05, ...
    'N_BOOT', 200, 'SEED', 1, 'DO_RESP', false, 'CLUSTER_P', 0.05, 'CLUSTER_ALPHA', 0.01, 'N_PERM', 500, ...
    'MIN_CLUSTER_BINS', 3, 'MIN_EFFECT', 0.02, 'RESP_SUFFIX', '_daybal', 'WITHIN_SITE', true);
if strcmpi(MONKEY, 'F'), P0.SNR_THR = 0.1;  P0.N_GC = 2; end
V = {'base', 0, 'sig'; 'm025', 0.25, 'sig'; 'm050', 0.5, 'sig'; 'all', 0, 'all'; 'm025all', 0.25, 'all'};
out = fullfile(cfg.resultsDir, sprintf('nature_explore_yield_%s.txt', upper(MONKEY)));
fid = fopen(out, 'w');
fprintf(fid, 'Monkey %s, day-balanced, within-site latencies, 200 bootstraps\n', upper(MONKEY));
fprintf(fid, '%-8s %-3s | pairs thin/med/thick | sites (SNR / used) | latency thin/med/thick [CI] | thin-thick ms [CI] | P thin-thick\n', 'variant', 'area');
for v = 1:size(V, 1)
    P = P0;  P.RF_MARGIN_DEG = V{v, 2};  P.SITE_SEL = V{v, 3};
    for ar = {'V1', 'V4', 'IT'}
        D = compute_tier_along(ar{1}, P);
        np = squeeze(sum(D.nPairsP, 3))';
        fprintf(fid, '%-8s %-3s | %5d %5d %5d | %3d / %3d | %s [%s %s] | %s | %.3f\n', V{v,1}, ar{1}, np, ...
            D.nSitesSNR, D.nSitesSig, mat2str(round(D.latP')), mat2str(round(D.latPCI(1,:))), mat2str(round(D.latPCI(2,:))), ...
            mat2str(round(D.latDiff.thinThick)), D.pLat.thinThick);
    end
end
fclose(fid);
type(out);
