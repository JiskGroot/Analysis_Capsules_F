%% run_fig4.m
% Rebuilds draft Fig. 4 from the raw normMUA files: a (9-position surface),
% b (grid modulation map), c,d (V4 / IT, complex stimuli). Outputs go to
% results\fig4.
%   main panels : fig4a_surface_N_all_array (or flat: fig4a_clean_N),
%                 fig4b_grid_map_F, fig4cd_v4_it
%   combined    : fig4_nature (a-d, 183 mm), fig4_nature_amap (a as flat map)
%   final       : fig4.ai / fig4.pdf / fig4.png (fig4_nature_ai + run_fig4_illustrator.ps1)
%   checks      : 4a balanced arrays (array/channel weighted), fig4a_qc_N
%                 (flat comparison with Paolo's saved v1_signal), 4a monkey F,
%                 4b monkey N, 4b flipped like the draft

here = fileparts(mfilename('fullpath'));
cd(here);
OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4';

fig4_build_cache;                                   % skips caches that exist

runs4a = {'N', 'all', 'array'; 'N', 'balanced', 'array'; 'N', 'balanced', 'channel'; ...
          'F', 'all', 'array'; 'F', 'balanced', 'array'};
for k = 1:size(runs4a, 1)
    MONKEY = runs4a{k, 1}; CHAN_SET = runs4a{k, 2}; POOL = runs4a{k, 3}; SNR_TH = 2;
    fig4a_surface;
    close all
end
for M = 'NF'
    MONKEY = M;
    fig4a_qc;
    close all
end

for M = 'NF'
    MONKEY = M; SNR_TH = 2; WIN = [200 500];
    fig4a_clean;                                    % flat map + per-position profile
    close all
end

runs4b = {'F', false; 'F', true; 'N', false};
for k = 1:size(runs4b, 1)
    MONKEY = runs4b{k, 1}; FLIP_LIKE_DRAFT = runs4b{k, 2}; SNR_TH = 5; WIN = [200 500];
    fig4b_grid_map;
    close all
end

% 4c,d: V4 and IT, complex-stimulus experiment (comp_back100)
fig4cd_build_cache;                                 % skips caches that exist
for tr = {'all', 'v1'}
    TRIALS = tr{1}; SNR_TH = 2; WIN = [200 500];
    fig4cd_v4_it;
    close all
end

% combined Nature-style figure (183 mm): a as 3D surface (default) and as flat map
for st = {'surface', 'map'}
    A_STYLE = st{1}; CD_FILE = 'fig4cd_v4_it';
    fig4_nature;
    close all
end

% final figure: data layer for Illustrator + example stimuli; then run
% fig4_layout.jsx in Illustrator (run_fig4_illustrator.ps1) -> fig4.ai / .pdf / .png
MONKEY = 'N'; SNR_TH = 2; WIN = [200 500];
fig4a_matched;                                      % same sites + images at all 9 positions (check)
close all
fig4a_within;                                       % within-site profile, site bootstrap (check)
close all
fig4a_final;                                        % final panel a: within-site, no baseline, hierarchical bootstrap
close all
FINAL = 'raw'; fig4cd_latency_final;                % c,d latency: unsmoothed fit, bootstrap CI
fig4_stim_schematic;
fig4_nature_ai;
close all
