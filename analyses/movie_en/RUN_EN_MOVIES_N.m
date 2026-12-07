% RUN_EN_MOVIES_N  Decoder-weight attention movies, Nilson lines (V1, V4, IT).
% IT is not in Pieter's script; en_base_N_IT adds it with the same rules.
%
% No cross-validation: training trials = test trials throughout.
% 1. Pieter's in-sample elastic net (Attention_decoding_sparse_linear_V1_V4;
%    alpha 0.5, lambda with maximum in-sample accuracy on 300-500 ms)
% 2. en_movie_compute_N: per-bin refit at that alpha/lambda, weights averaged
%    over a sliding window of MABins bins (1:8, 2:9, ...)
% 3. en_movie_render_N: movies coloured by the decoder weight, plus the
%    same sites/windows coloured by T - D for comparison
% 4. Summary figure: accuracy over time, weight-vs-T-D similarity, stills

if ~exist('Hyper', 'var')
    Hyper = 'insample'; % 'insample' (alpha 0.5, max in-sample acc) or 'cv' (Pieter's CV lasso alpha/lambda)
end
BinMs = 10;
MABins = 8;
StillCentres = [80 120 160 200 240 300 400]; % window centres (ms)
Scales = {'old', 'late'}; % old-movie colour scale, and one that does not saturate late

cfg = config();
outDir = fullfile(cfg.resultsDir, 'movie_en_N');
if ~exist(outDir, 'dir'), mkdir(outDir); end

baseFile = fullfile(cfg.resultsDir, ...
    'Attention_decoder_sparse_linear_V1_V4_quartetCentered_minSites20_N.mat');
if ~isfile(baseFile)
    Attention_decoding_sparse_linear_V1_V4('MakeFigure', true);
end
PP = en_paths('N');
B0 = [];
if isfile(PP.baseFile), B0 = load(PP.baseFile, 'OUT'); end
if isempty(B0) || ~isfield(B0.OUT, 'IT')
    en_base_N_IT();
end
clear B0

if strcmp(Hyper, 'cv')
    cvFile = fullfile(cfg.resultsDir, ...
        'Attention_decoder_elastic_net_CV_V1_V4_quartetCentered_minSites20_N.mat');
    if ~isfile(cvFile)
        Attention_decoding_elastic_net_CV_V1_V4('MakeFigure', true);
    end
end

% per-bin fits always use all trials (train = test); Hyper only sets alpha/lambda
enFile = fullfile(outDir, sprintf('en_timeresolved_N_bin%d_ma%d_%s.mat', BinMs, MABins, Hyper));
areas = PP.areas;
if strcmp(Hyper, 'cv'), areas = {'V1', 'V4'}; end % no CV hyperparameters for IT
missing = areas;
if isfile(enFile)
    E0 = load(enFile, 'EN');
    missing = areas(~isfield(E0.EN, areas));
    clear E0
end
if ~isempty(missing)
    en_movie_compute_N('BinMs', BinMs, 'MABins', MABins, 'Hyper', Hyper, ...
        'DoCV', false, 'SaveFile', enFile, 'Areas', missing);
end

values = {'td', 'weight'};
for sc = 1:numel(Scales)
    MM = struct();
    for a = 1:numel(areas)
        for v = 1:2
            MM.(areas{a}).(values{v}) = en_movie_render_N('Area', areas{a}, ...
                'Value', values{v}, 'EnFile', enFile, 'Scale', Scales{sc}, ...
                'RenderMovie', ~isfile(movieName(outDir, areas{a}, values{v}, enFile, Scales{sc})));
        end
    end
    en_movie_summary_N(enFile, MM, StillCentres, outDir);
end

% position-specific versions: per-quartet T - D and the decoder contribution
% (raw weight x T - D), late colour scale only
values2 = {'tdq', 'contrib'};
MM = struct();
for a = 1:numel(areas)
    for v = 1:2
        MM.(areas{a}).(values2{v}) = en_movie_render_N('Area', areas{a}, ...
            'Value', values2{v}, 'EnFile', enFile, 'Scale', 'late', ...
            'RenderMovie', ~isfile(movieName(outDir, areas{a}, values2{v}, enFile, 'late')));
    end
end
en_movie_summary_N(enFile, MM, StillCentres, outDir, values2, '_contrib');

function f = movieName(outDir, area, value, enFile, scale)
[~, tag] = fileparts(enFile);
tag = strrep(tag, 'en_timeresolved_N_', '');
lbl = value;
if strcmp(value, 'weight'), lbl = 'enweight'; end
sfx = '';
if strcmp(scale, 'late'), sfx = '_latescale'; end
K = 500;
if strcmp(area, 'IT'), K = 50; end
f = fullfile(outDir, sprintf('%s_attention_%s_N_%s_K%d_stim038%s.mp4', area, lbl, tag, K, sfx));
end
