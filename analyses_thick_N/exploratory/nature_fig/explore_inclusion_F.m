% explore_inclusion_F.m
% Monkey F has 72 stimuli and weak per-site modulation (V1: 3, IT: 1 site with
% significant A > D at SNR >= 0.7), so the monkey N settings leave too few
% sites. This compares relaxed settings: SNR threshold, site selection and
% number of distance bins. Writes results_thick_F/nature_explore_inclusion_F_<TAG>.txt

cfg = config_thick_F();

base = struct( ...
    'MONKEY', 'F', 'N_GC', 3, 'MIN_ALONG_PX', 0, 'MIN_GAP_PX', round(cfg.pixPerDeg), ...
    'SNR_THR', 0.5, 'EXCLUDE_OVERLAP', true, ...
    'FIT_TRANGE', [-200 500], 'MIN_PAIRS', 20, 'MIN_R2', 0.4, 'MIN_BOOT_OK', 0.5, ...
    'SITE_SEL', 'all', 'ONE_SIDED', true, 'pThresh', 0.05, ...
    'N_BOOT', 200, 'SEED', 1, 'DO_RESP', false, ...
    'CLUSTER_P', 0.05, 'CLUSTER_ALPHA', 0.01, 'N_PERM', 1000, ...
    'MIN_CLUSTER_BINS', 3, 'MIN_EFFECT', 0.02);

V = {};
for snr = [0.3 0.5]
    for nb = [2 3]
        v = base; v.SNR_THR = snr; v.N_GC = nb; v.SITE_SEL = 'all';
        v.name = sprintf('F snr%.1f bins%d allSNR', snr, nb); V{end+1} = v; %#ok<SAGROW>
        v = base; v.SNR_THR = snr; v.N_GC = nb; v.SITE_SEL = 'sig';
        v.name = sprintf('F snr%.1f bins%d sig05-1s', snr, nb); V{end+1} = v; %#ok<SAGROW>
    end
end
if ~exist('VI', 'var'), VI = 1:numel(V); end
if ~exist('TAG', 'var'), TAG = 'all'; end

areas = {'V1', 'V4', 'IT'};
fid = fopen(fullfile(cfg.resultsDir, ['nature_explore_inclusion_F_' TAG '.txt']), 'w');
for vi = VI
    P = V{vi};
    print_both(fid, '\n=== %s ===\n', P.name);
    for ai = 1:3
        D = compute_tier_along(areas{ai}, P);
        print_both(fid, '%s  sites %3d | pairs/tier %s | lat thin/med/thick %s  CI-width %s | P thin-thick %.3f | fail frac pooled %s\n', ...
            areas{ai}, D.nSitesSig, mat2str(squeeze(sum(D.nPairsP, 3))'), mat2str(round(D.latP')), ...
            mat2str(round(diff(D.latPCI, 1, 1))), D.pLat.thinThick, mat2str(round(D.failFracP', 2)));
        print_both(fid, '      slope ms/deg %s  CI lo %s hi %s | bin fail max %s\n', ...
            mat2str(round(D.slope', 1)), mat2str(round(D.slopeCI(1,:), 1)), mat2str(round(D.slopeCI(2,:), 1)), ...
            mat2str(round(max(D.failFrac, [], 2)', 2)));
    end
end
fclose(fid);

function print_both(fid, varargin)
fprintf(1, varargin{:});
fprintf(fid, varargin{:});
end
