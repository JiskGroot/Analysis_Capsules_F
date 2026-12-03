% build_nature_cache.m
% Computes the V1 / V4 / IT data behind make_nature_figure.m and caches it,
% so figure layout iterations do not repeat the bootstrap.
%
% Inclusion settings were chosen with explore_inclusion.m
% (results_thick/nature_explore_inclusion_c*.txt):
%   * no minimum distance from the junction (RF must project onto the arm, along >= 0)
%   * RF centre >= 1 deg from the other arm, so it samples one object only
%   * 4 equal-count distance bins
%   * sites: SNR >= 0.7 and attended > distractor at 300-500 ms (one-sided P < 0.05)

% Set MONKEY = 'F' before running for monkey F (default 'N').
if ~exist('MONKEY', 'var'), MONKEY = 'N'; end
if strcmpi(MONKEY, 'F'), cfg = config_thick_F(); else, cfg = config_thick(); end

P = struct( ...
    'MONKEY',           upper(MONKEY), ...
    'N_GC',             4, ...
    'MIN_ALONG_PX',     0, ...
    'MIN_GAP_PX',       round(1.0 * cfg.pixPerDeg), ...   % 1 deg (N 45 px, F 38 px)
    'SNR_THR',          0.7, ...
    'EXCLUDE_OVERLAP',  true, ...
    'FIT_TRANGE',       [-200 500], ...
    'MIN_PAIRS',        20, ...
    'MIN_R2',           0.4, ...
    'MIN_BOOT_OK',      0.5, ...      % bin needs >= 50% successful bootstrap fits
    'MIN_SITES',        5, ...        % area needs >= 5 modulated sites for latencies
    'SITE_SEL',         'sig', ...
    'ONE_SIDED',        true, ...
    'pThresh',          0.05, ...
    'N_BOOT',           1000, ...
    'SEED',             1, ...
    'DO_RESP',          true, ...
    'CLUSTER_P',        0.05, ...     % cluster-forming threshold (one-sided t-test)
    'CLUSTER_ALPHA',    0.01, ...     % cluster-level permutation P
    'N_PERM',           2000, ...
    'MIN_CLUSTER_BINS', 3, ...        % >= 30 ms
    'MIN_EFFECT',       0.02);        % peak mean A - D >= 0.02 (2% of site peak response)

% Monkey F: 72 stimuli (N: 216) and much lower SNR (5% of V1 sites reach 0.7,
% N: 33%), so two settings are relaxed; everything else is identical.
% SNR >= 0.1 only relaxes visual responsiveness: latency sites must still show
% significant attentional enhancement (one-sided P < 0.05). Chosen with
% explore_inclusion_F.m and explore_rescue_F.m (results_thick_F/*.txt).
if strcmpi(MONKEY, 'F')
    P.SNR_THR = 0.1;
    P.N_GC    = 2;
end

% Array-only variant (each site counted only on its own array's family) with
% day-balanced responses: set ARRAY_ONLY = true before running.
if exist('ARRAY_ONLY', 'var') && ARRAY_ONLY
    P.ARRAY_ONLY  = true;
    P.RESP_SUFFIX = '_daybal';
end
% Day-balanced responses for all families, latencies within site:
% set DAYBAL = true before running.
if exist('DAYBAL', 'var') && DAYBAL
    P.RESP_SUFFIX = '_daybal';
    P.WITHIN_SITE = true;
end
% RF-overlap inclusion (RF centre within width/2 + 0.25 deg of the arm axis):
% set RFOV = true (together with DAYBAL).
if exist('RFOV', 'var') && RFOV
    P.RF_MARGIN_DEG = 0.25;
    P.FALLBACK_ALL  = true;
end

areas = {'V1', 'V4', 'IT'};
DATA  = struct();
for ai = 1:numel(areas)
    tic;
    DATA.(areas{ai}) = compute_tier_along(areas{ai}, P);
    fprintf('[%s] done in %.0f s\n\n', areas{ai}, toc);
end

if ~exist('CACHE_NAME', 'var'), CACHE_NAME = 'nature_fig_cache.mat'; end
cacheFile = fullfile(cfg.resultsDir, CACHE_NAME);
save(cacheFile, 'DATA', 'P', '-v7.3');
fprintf('Saved cache: %s\n', cacheFile);
