% EXPORT_DENSE_CACHE  Reduced frame data (dots only) of the clean movies, one monkey (Mk = 'N'
% or 'F'), for RUN_DENSE_F.m (2026-12-09; moved from scratch 2026-12-10).
%   Workspace: Mk (required), Areas (default {'V1'}), Types (default {'att','act'}; also 'dec').
% Saves results/clean_vids/cache_dense/<Mk>_<type>_<area>.mat. Activity exports also carry the
% signed values/gate (Vs, Gs) and the suppression threshold/minimum (thrNeg, bot).
repo = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
res = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results';
% Fine time steps (2026-12-18): workspace StepTag (e.g. '_5ms') = activity from the response
% summaries with 10-ms windows every 5 ms (build_resp_fine.m), point caches *_act_points_5ms.mat,
% the 3-bin (30 ms) time median of make_activity_movie_clean widened to the same 30 ms
% (TimeMedianBins), output in cache_dense_5ms. Attention likewise from the 5-ms attention caches
% (build_att_fine.m) with AttTimeMedianBins.
if ~exist('StepTag', 'var'), StepTag = ''; end
if ~exist('TimeMedianBins', 'var'), TimeMedianBins = 3; end
cacheDir = fullfile(res, 'clean_vids', ['cache_dense' StepTag]); if ~exist(cacheDir, 'dir'), mkdir(cacheDir); end
here = fullfile(repo, 'analyses', 'final_vids');
if ~exist('Areas', 'var'), Areas = {'V1'}; end
if ~exist('Types', 'var'), Types = {'att', 'act'}; end
setP = @() setPathsL(repo, Mk);
setP();
if Mk == 'N'
    cfg = config();
    Sg = load(fullfile(cfg.logsDir, 'ObjAtt_lines_monkeyN_20220201_B1'), 'ALLCOORDS'); AC = Sg.ALLCOORDS;
    Sr = load(fullfile(cfg.logsDir, 'RTAB384.mat'), 'RTAB384'); AT = Sr.RTAB384; stimID = 38; nm = 'Nilson';
    attCache = struct('V1', fullfile(res, 'post_affine_delta_points_allbins_stim38_d12_r1203_allvis_snr0p70_wdprime.mat'), ...
        'V4', fullfile(res, 'post_affine_delta_points_allbins_V4_N_stim038_d12_allvis_snr0p70_wdprime.mat'), ...
        'IT', fullfile(res, 'post_affine_delta_points_allbins_IT_N_stim038_d12_pTD0p050_top5_0p70_allresp_r1203.mat'));
else
    cfg = config_figaro();
    Sg = load(fullfile(cfg.logsDir, 'ObjAtt_lines_monkeyF_20240402_B1'), 'ALLCOORDS'); AC = Sg.ALLCOORDS;
    Sr = load(fullfile(cfg.logsDir, 'RANDTAB_lines_monkeyF_BMP.mat'), 'ALLTAB'); AT = Sr.ALLTAB; stimID = 37; nm = 'Figaro';
    C = fullfile(res, 'movie_v2_cache_daycorr');
    attCache = struct('V1', fullfile(C, 'post_affine_delta_points_allbins_V1_F_stim037_d12_allvis_snr0p50_wdprime.mat'), ...
        'V4', fullfile(C, 'post_affine_delta_points_allbins_V4_F_stim037_d12_allvis_snr0p50_wdprime.mat'), ...
        'IT', fullfile(C, 'post_affine_delta_points_allbins_IT_F_stim037_d12_pTD0p100_top5_0p50_allresp_mask0p50.mat'));
end
alongW = struct('V1', 1, 'V4', 1, 'IT', 2);
keep = {'kind','W','H','img','tw','tC','frames','thr','top','xs','ys','V','G','arm','isSyn','dotPx','width','title'};
for a = Areas
    ar = a{1};
    for ty = Types
        switch ty{1}
            case 'att'
                % StepTag (2026-12-18): 5-ms attention caches from build_att_fine.m; the 5-bin (50 ms)
                % running median of render_att_clean spans the same +-20 ms (AttTimeMedianBins = 9)
                attFile = attCache.(ar); if ~isempty(StepTag), attFile = strrep(attFile, '.mat', [StepTag '.mat']); end
                % 2026-12-23: Nilson IT with the sites of the GC analysis (SNR > 0.7, as V1 and V4), restrict_att_sites_N_IT.m
                if ~isempty(StepTag) && Mk == 'N' && strcmp(ar, 'IT'), attFile = strrep(attFile, '_5ms.mat', '_gcsites_5ms.mat'); end
                if ~exist('AttTimeMedianBins', 'var'), AttTimeMedianBins = 5; end
                E = render_att_clean(attFile, AC, AT, stimID, '', 'Title', [nm ' ' ar], 'AlongSigmaW', alongW.(ar), 'Export', true, 'TimeMedian', AttTimeMedianBins);
            case 'dec'
                dc = fullfile(res, 'clean_vids', 'cache', sprintf('%s_%s_dec_points.mat', Mk, ar));
                E = render_att_clean(dc, AC, AT, stimID, '', 'Title', [nm ' ' ar], 'AlongSigmaW', alongW.(ar), 'UseWeights', false, 'Export', true);
            case 'act'
                s = fileread(fullfile(here, 'styleB_jobs', sprintf('job_%s_%s_act_clean.m', Mk, ar)));
                s = strrep(s, '''CacheOnly'', 0)', sprintf('''CacheOnly'', 0, ''Export'', true, ''TimeMedian'', %d)', TimeMedianBins));
                % 2026-12-23 (user): the smooth movies (StepTag exports) use recorded units only, also as
                % input: Figaro's jobs add synthetic on-object dots (SynthOnObject) that are never drawn in
                % the smooth movies but did enter the pooled field and the colour limits
                if ~exist('SynthInput', 'var'), SynthInput = isempty(StepTag); end
                if ~SynthInput
                    s = strrep(s, '''SynthOnObject'', true', '''SynthOnObject'', false');
                    assert(~contains(s, '''SynthOnObject'', true'), 'SynthOnObject patch failed');
                end
                if ~isempty(StepTag)
                    s = strrep(s, 'Resp_capsules_N_d12.mat', ['Resp_capsules_N_d12' StepTag '.mat']);
                    s = strrep(s, 'Resp_capsules_F_d12.mat', ['Resp_capsules_F_d12' StepTag '.mat']);
                    s = strrep(s, '_act_points.mat', ['_act_points' StepTag '.mat']);
                    assert(contains(s, ['_act_points' StepTag '.mat']) && contains(s, ['d12' StepTag]), 'StepTag patch failed');
                end
                s = regexprep(s, '^make_activity_movie_clean\(', 'Eact = make_activity_movie_clean(', 'lineanchors');
                tf = [tempname '.m']; fid = fopen(tf, 'w'); fwrite(fid, s); fclose(fid);
                run(tf); close all force; E = Eact; setP();
        end
        Es = struct(); for f = keep, Es.(f{1}) = E.(f{1}); end
        for f = {'Vs', 'Gs', 'thrNeg', 'bot'}, if isfield(E, f{1}), Es.(f{1}) = E.(f{1}); end, end
        Es.kind = ty{1};
        save(fullfile(cacheDir, sprintf('%s_%s_%s.mat', Mk, ty{1}, ar)), '-struct', 'Es', '-v7.3');
        P = style_prep(E); xi = min(E.W, max(1, round(E.xs))); yi = min(E.H, max(1, round(E.ys)));
        onObj = P.obj(sub2ind([E.H E.W], yi, xi));
        fprintf('EXPORT %s %s %s: dots %d (real %d, synthetic %d) | real on object %d, background %d | arm1 %d arm2 %d | dotPx %.1f\n', ...
            Mk, ty{1}, ar, numel(E.xs), nnz(~E.isSyn), nnz(E.isSyn), nnz(~E.isSyn & onObj), nnz(~E.isSyn & ~onObj), ...
            nnz(~E.isSyn & E.arm == 1), nnz(~E.isSyn & E.arm == 2), E.dotPx);
    end
end

function setPathsL(repo, mk)
restoredefaultpath;
addpath(repo); addpath(genpath(fullfile(repo, 'core'))); addpath(genpath(fullfile(repo, 'utils')));
if mk == 'F', addpath(genpath(fullfile(repo, 'analyses_figaro'))); else, addpath(genpath(fullfile(repo, 'analyses'))); end
addpath(fullfile(repo, 'analyses', 'final_vids'), '-begin');
end
