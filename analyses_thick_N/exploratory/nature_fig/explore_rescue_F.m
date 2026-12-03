% explore_rescue_F.m
% Can monkey F's latency estimates be rescued by more lenient or smarter
% filtering? Pooled over distance (one latency per width and area).
% Variants: SNR threshold, site-selection P, fit smoothing, other-arm gap,
% and fixed RF-distance windows (WIN, set by caller). Writes
% results_thick_F/nature_explore_rescue_F_<TAG>.txt

if ~exist('MONKEY', 'var'), MONKEY = 'F'; end
if strcmpi(MONKEY, 'F'), cfg = config_thick_F(); else, cfg = config_thick(); end

base = struct( ...
    'MONKEY', upper(MONKEY), 'N_GC', 1, 'MIN_ALONG_PX', 0, 'MIN_GAP_PX', round(cfg.pixPerDeg), ...
    'SNR_THR', 0.3, 'EXCLUDE_OVERLAP', true, ...
    'FIT_TRANGE', [-200 500], 'MIN_PAIRS', 20, 'MIN_R2', 0.4, 'MIN_BOOT_OK', 0.5, 'MIN_SITES', 5, ...
    'SITE_SEL', 'sig', 'ONE_SIDED', true, 'pThresh', 0.05, 'FIT_SMOOTH', 1, ...
    'N_BOOT', 200, 'SEED', 1, 'DO_RESP', false, ...
    'CLUSTER_P', 0.05, 'CLUSTER_ALPHA', 0.01, 'N_PERM', 1000, ...
    'MIN_CLUSTER_BINS', 3, 'MIN_EFFECT', 0.02);

V = {};
add = @(V, v, nm) [V, {setfield(v, 'name', nm)}]; %#ok<SFLD>
v = base;                                   V = add(V, v, 'snr0.3 p05');
v = base; v.SNR_THR = 0.2;                  V = add(V, v, 'snr0.2 p05');
v = base; v.SNR_THR = 0.1;                  V = add(V, v, 'snr0.1 p05');
v = base; v.pThresh = 0.10;                 V = add(V, v, 'snr0.3 p10');
v = base; v.SNR_THR = 0.2; v.pThresh = 0.10; V = add(V, v, 'snr0.2 p10');
v = base; v.FIT_SMOOTH = 3;                 V = add(V, v, 'snr0.3 p05 smooth3');
v = base; v.SNR_THR = 0.2; v.pThresh = 0.10; v.FIT_SMOOTH = 3; V = add(V, v, 'snr0.2 p10 smooth3');
v = base; v.MIN_GAP_PX = 0;                 V = add(V, v, 'snr0.3 p05 nogap');
v = base; v.SITE_SEL = 'all'; v.FIT_SMOOTH = 3; V = add(V, v, 'snr0.3 allSNR smooth3');
v = base; v.SNR_THR = 0.5; v.SITE_SEL = 'all'; v.FIT_SMOOTH = 3; V = add(V, v, 'snr0.5 allSNR smooth3');
if exist('WIN', 'var')                      % fixed RF-distance windows
    for w = 1:size(WIN, 1)
        v = base; v.ALONG_WIN_DEG = WIN(w, :);
        V = add(V, v, sprintf('snr0.3 p05 win%.1f-%.1f', WIN(w, 1), WIN(w, 2)));
        v = base; v.ALONG_WIN_DEG = WIN(w, :); v.SNR_THR = 0.2; v.pThresh = 0.10; v.FIT_SMOOTH = 3;
        V = add(V, v, sprintf('snr0.2 p10 smooth3 win%.1f-%.1f', WIN(w, 1), WIN(w, 2)));
    end
end
if ~exist('VI', 'var'), VI = 1:numel(V); end
if ~exist('TAG', 'var'), TAG = 'all'; end

areas = {'V1', 'V4', 'IT'};
fid = fopen(fullfile(cfg.resultsDir, ['nature_explore_rescue_' upper(MONKEY) '_' TAG '.txt']), 'w');
for vi = VI
    P = V{vi};
    print_both(fid, '\n=== %s ===\n', P.name);
    for ai = 1:3
        D = compute_tier_along(areas{ai}, P);
        print_both(fid, '%s sites %3d | pairs/tier %s | lat %s CI-lo %s CI-hi %s | P thin-thick %.3f thin-med %.3f | dist med (deg) %s\n', ...
            areas{ai}, D.nSitesSig, mat2str(squeeze(sum(D.nPairsP, 3))'), mat2str(round(D.latP')), ...
            mat2str(round(D.latPCI(1, :))), mat2str(round(D.latPCI(2, :))), D.pLat.thinThick, D.pLat.thinMedium, ...
            mat2str(round(D.alongTierDeg(:, 2)', 1)));
    end
end
fclose(fid);

function print_both(fid, varargin)
fprintf(1, varargin{:});
fprintf(fid, varargin{:});
end
