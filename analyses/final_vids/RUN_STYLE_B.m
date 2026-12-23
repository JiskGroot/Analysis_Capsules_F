% RUN_STYLE_B  Clean display movies in drawing style B ("soft dots, no haze"),
% chosen by the user from the style gallery on 2026-12-07.
%
% Set before running:  Monkey = 'N' or 'F';  Parts = {'act','att','dec'} (default all)
%
% Data and timing are those of the 2026-12-04 clean movies (no temporal smoothing
% across bins except a running median, low-rank spatial projection per bin, 10-ms
% bins, -50..500 ms, label = bin centre):
%   act : make_activity_movie_clean (same sites/projection as the standard activity
%         movies; Figaro with KNN on-object fill), via the patched job copies in
%         styleB_jobs/ and the cached projected points in results/clean_vids/cache
%   att : render_att_clean on the 10-ms post-affine T-D caches
%   dec : render_att_clean on dec_clean_cache (fixed late EN weight x T-D per
%         10-ms bin, no sliding window), site weights off (EN weight already in)
% Only the drawing differs from the 12-04 clean movies: no smooth haze, dots
% 1.3x larger with soft edges (style_frame.m, style 'B').
% Output: results/clean_vids/styleB/<M>_<type>_<area>_stimNNN_B.mp4

if ~exist('Monkey', 'var'), error('set Monkey = ''N'' or ''F'''); end
if ~exist('Parts', 'var'), Parts = {'act', 'att', 'dec'}; end
repo = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
res = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results';
cv = fullfile(res, 'clean_vids');
outDir = fullfile(cv, 'styleB'); if ~exist(outDir, 'dir'), mkdir(outDir); end
cacheDir = fullfile(cv, 'cache');
here = fullfile(repo, 'analyses', 'final_vids');
S = struct('id', 'B', 'name', 'Soft dots, no haze', 'base', 'stim', 'under', 0, ...
    'dots', 'soft', 'cmap', 'hot', 'dotScale', 1.3);
areas = {'V1', 'V4', 'IT'};
alongW = struct('V1', 1, 'V4', 1, 'IT', 2);
% attention display threshold factor (render_att_clean 'Margin', x 99.5th prct of the
% pre-stimulus profile). 2026-12-10, user: Nilson V4/IT attention seemed to ignite mid-arm
% instead of near the start as in the original movies. The default 1.1 shows the weak early
% T-D, which in Nilson V4 sits at the far end (the junction itself is negative); the strong
% signal spreads outward from near the start (half-max V4 1-3 widths 125 ms -> tip 225 ms).
% Higher thresholds show that spread: N V4 2.5, N IT 1.4 (2.0+ hides IT until ~250 ms).
% Tests: final_vids/logs/signed/N_att_thr_test.png, N_att_thr_IT.png. Figaro stays at 1.1 (att_Figaro_oldthr_vs_newthr in final_vids/compare).
attMargin = struct('N', struct('V1', 1.1, 'V4', 2.5, 'IT', 1.4), ...
                   'F', struct('V1', 1.1, 'V4', 1.1, 'IT', 1.1));   % F: 1.1 (user compared 1.1 vs N's
                   % factors: at 1.1 Figaro already spreads from the start; 2.5 hid half of V4)
nm = struct('N', 'Nilson', 'F', 'Figaro');
stim = struct('N', 38, 'F', 37);

setPaths(repo, Monkey);
if Monkey == 'N'
    cfg = config();
    Sg = load(fullfile(cfg.logsDir, 'ObjAtt_lines_monkeyN_20220201_B1'), 'ALLCOORDS'); AC = Sg.ALLCOORDS;
    Sr = load(fullfile(cfg.logsDir, 'RTAB384.mat'), 'RTAB384'); AT = Sr.RTAB384;
    attCache = struct( ...
        'V1', fullfile(res, 'post_affine_delta_points_allbins_stim38_d12_r1203_allvis_snr0p70_wdprime.mat'), ...
        'V4', fullfile(res, 'post_affine_delta_points_allbins_V4_N_stim038_d12_allvis_snr0p70_wdprime.mat'), ...
        'IT', fullfile(res, 'post_affine_delta_points_allbins_IT_N_stim038_d12_pTD0p050_top5_0p70_allresp_r1203.mat'));
else
    cfg = config_figaro();
    Sg = load(fullfile(cfg.logsDir, 'ObjAtt_lines_monkeyF_20240402_B1'), 'ALLCOORDS'); AC = Sg.ALLCOORDS;
    Sr = load(fullfile(cfg.logsDir, 'RANDTAB_lines_monkeyF_BMP.mat'), 'ALLTAB'); AT = Sr.ALLTAB;
    C = fullfile(res, 'movie_v2_cache_daycorr');
    attCache = struct( ...
        'V1', fullfile(C, 'post_affine_delta_points_allbins_V1_F_stim037_d12_allvis_snr0p50_wdprime.mat'), ...
        'V4', fullfile(C, 'post_affine_delta_points_allbins_V4_F_stim037_d12_allvis_snr0p50_wdprime.mat'), ...
        'IT', fullfile(C, 'post_affine_delta_points_allbins_IT_F_stim037_d12_pTD0p100_top5_0p50_allresp_mask0p50.mat'));
end

if ~exist('Areas', 'var'), Areas = areas; end
for a = Areas
    ar = a{1}; ttl = [nm.(Monkey) ' ' ar];
    of = @(ty) fullfile(outDir, sprintf('%s_%s_%s_stim%03d_B.mp4', Monkey, ty, ar, stim.(Monkey)));
    if any(strcmp(Parts, 'att'))
        E = render_att_clean(attCache.(ar), AC, AT, stim.(Monkey), '', 'Title', ttl, ...
            'AlongSigmaW', alongW.(ar), 'Margin', attMargin.(Monkey).(ar), 'Export', true);
        write_style_movie(E, of('att'), S, ttl);
    end
    if any(strcmp(Parts, 'dec'))
        % caches are made by dec_clean_cache (needs the analyses/ path; see RUN_STYLE_B_all)
        dc = fullfile(cacheDir, sprintf('%s_%s_dec_points.mat', Monkey, ar));
        assert(exist(dc, 'file') == 2, 'missing decoder cache %s (run dec_clean_cache first)', dc);
        E = render_att_clean(dc, AC, AT, stim.(Monkey), '', 'Title', ttl, ...
            'AlongSigmaW', alongW.(ar), 'UseWeights', false, 'Export', true);
        write_style_movie(E, of('dec'), S, ttl);
    end
    if any(strcmp(Parts, 'act'))
        E = actExport(fullfile(here, 'styleB_jobs', sprintf('job_%s_%s_act_clean.m', Monkey, ar)), repo, Monkey);
        write_style_movie(E, of('act'), S, ttl);
        setPaths(repo, Monkey);
    end
end

function setPaths(repo, mk)
restoredefaultpath;
addpath(repo); addpath(genpath(fullfile(repo, 'core'))); addpath(genpath(fullfile(repo, 'utils')));
if mk == 'F', addpath(genpath(fullfile(repo, 'analyses_figaro'))); else, addpath(genpath(fullfile(repo, 'analyses'))); end
addpath(fullfile(repo, 'analyses', 'final_vids'), '-begin');
end

function Eact = actExport(jobFile, repo, mk)
% run the patched activity driver with Export on (uses the cached projected points)
s = fileread(jobFile);
s = strrep(s, '''CacheOnly'', 0)', '''CacheOnly'', 0, ''Export'', true)');
s = regexprep(s, '^make_activity_movie_clean\(', 'Eact = make_activity_movie_clean(', 'lineanchors');
assert(contains(s, 'Eact = make_activity_movie_clean(') && contains(s, '''Export'', true'), 'job patch failed: %s', jobFile);
setPaths(repo, mk);
tf = [tempname '.m']; fid = fopen(tf, 'w'); fwrite(fid, s); fclose(fid);
run(tf);
close all force;
end
