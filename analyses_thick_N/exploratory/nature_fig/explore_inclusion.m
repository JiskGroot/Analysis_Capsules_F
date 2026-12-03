% explore_inclusion.m
% Compares inclusion choices for the width x distance latency analysis:
% distance floor, number of distance bins and site selection.
% Writes results_thick/nature_explore_inclusion.txt (and .mat).

cfg = config_thick();

base = struct( ...
    'N_GC', 3, 'MIN_ALONG_PX', 0, 'SNR_THR', 0.7, 'EXCLUDE_OVERLAP', true, ...
    'FIT_TRANGE', [-200 500], 'MIN_PAIRS', 20, 'MIN_R2', 0.4, ...
    'SITE_SEL', 'sig', 'ONE_SIDED', true, 'pThresh', 0.05, ...
    'N_BOOT', 200, 'SEED', 1, 'DO_RESP', false, ...
    'CLUSTER_P', 0.05, 'CLUSTER_ALPHA', 0.01, 'N_PERM', 1000, ...
    'MIN_CLUSTER_BINS', 3, 'MIN_EFFECT', 0.02);

V = {};
% reference = previous figure (150 px floor, two-sided p < 0.05)
v = base; v.name = 'ref: floor150 bins3 sig05-2s'; v.MIN_ALONG_PX = 150; v.ONE_SIDED = false; V{end+1} = v;
for nb = [3 4 5]
    v = base; v.N_GC = nb; v.name = sprintf('floor0 bins%d sig05-1s', nb); V{end+1} = v; %#ok<SAGROW>
    v = base; v.N_GC = nb; v.pThresh = 0.01; v.name = sprintf('floor0 bins%d sig01-1s', nb); V{end+1} = v; %#ok<SAGROW>
    v = base; v.N_GC = nb; v.SITE_SEL = 'all'; v.name = sprintf('floor0 bins%d allSNR', nb); V{end+1} = v; %#ok<SAGROW>
end
% RF centre must be at least 0.5 or 1 deg (22 / 45 px) from the other arm
for gp = [22 45]
    v = base; v.N_GC = 4; v.MIN_GAP_PX = gp; v.name = sprintf('floor0 bins4 sig05-1s gap%dpx', gp); V{end+1} = v; %#ok<SAGROW>
end

if ~exist('VI', 'var'), VI = 1:numel(V); end
if ~exist('TAG', 'var'), TAG = 'all'; end
areas = {'V1', 'V4', 'IT'};
R = struct('name', {}, 'area', {}, 'D', {});
fid = fopen(fullfile(cfg.resultsDir, ['nature_explore_inclusion_' TAG '.txt']), 'w');
pr = @(varargin) print_both(fid, varargin{:});
for vi = VI
    P = V{vi};
    pr('\n=== %s ===\n', P.name);
    for ai = 1:3
        D = compute_tier_along(areas{ai}, P);
        R(end+1) = struct('name', P.name, 'area', areas{ai}, 'D', D); %#ok<SAGROW>
        pr('%s  sites %3d | dist %.1f-%.1f deg (bin means) | lat thin/med/thick %s  CI-width %s | P thin-thick %.3f\n', ...
            areas{ai}, D.nSitesSig, min(D.xDeg(:)), max(D.xDeg(:)), mat2str(round(D.latP')), ...
            mat2str(round(diff(D.latPCI, 1, 1))), D.pLat.thinThick);
        pr('      slope ms/deg %s  CI lo %s hi %s  P(slope=0) %s | fail frac bins max %s\n', ...
            mat2str(round(D.slope', 1)), mat2str(round(D.slopeCI(1,:), 1)), mat2str(round(D.slopeCI(2,:), 1)), ...
            mat2str(round(D.pSlopeZero', 3)), mat2str(round(max(D.failFrac, [], 2)', 2)));
    end
end
fclose(fid);
save(fullfile(cfg.resultsDir, ['nature_explore_inclusion_' TAG '.mat']), 'R', 'V', '-v7.3');


function print_both(fid, varargin)
fprintf(1, varargin{:});
fprintf(fid, varargin{:});
end
