function P = en_paths(monkey)
%EN_PATHS File locations for the decoder movies, per monkey ('N' or 'F').
cfg = config();
P = struct();
P.tag = monkey;
switch monkey
    case 'N'
        P.name = 'Nilson';
        P.dataDir = fullfile(cfg.dataRoot, 'Mr Nilson');
        P.areas = {'V1', 'V4', 'IT'};
        % Pieter's V1/V4 output, plus IT from en_base_N_IT in one file
        P.pieterFile = fullfile(cfg.resultsDir, ...
            'Attention_decoder_sparse_linear_V1_V4_quartetCentered_minSites20_N.mat');
        P.baseFile = fullfile(cfg.resultsDir, 'movie_en_N', 'en_base_N.mat');
    case 'F'
        P.name = 'Figaro';
        P.dataDir = fullfile(cfg.dataRoot, 'Figaro');
        P.areas = {'V1', 'V4', 'IT'};
        P.baseFile = fullfile(cfg.resultsDir, 'movie_en_F', 'en_base_F.mat');
    otherwise
        error('Monkey must be ''N'' or ''F''.');
end
P.outDir = fullfile(cfg.resultsDir, ['movie_en_' monkey]);
if ~exist(P.outDir, 'dir'), mkdir(P.outDir); end
P.cacheFile = fullfile(P.outDir, sprintf('binned_normMUA_%s_bin10_-200_500.mat', monkey));
end
