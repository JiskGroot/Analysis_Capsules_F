% RUN_MOVIES_V2_F_stim037.m — same six movie_v2 movies as RUN_MOVIES_V2_F.m,
% but projected onto Figaro example stimulus 37 instead of 38 (added 2026-12-02).
%
% Why: F stim 37 has the same layout as stim 38 with target and distractor swapped,
% so the target is on the shallow arm, as in Nilson stim 38 and the EN decoder
% movies (results/movie_en_F/*stim037*). With stim 37 every lines movie has the
% target on the same leg.
%
% The Make_*_v2.m drivers are not edited: each is copied to tempdir with
% ExampleStimulus = 37 and run from there. Outputs and caches carry "stim037"
% in their names, so the stim038 files are not overwritten.

repoRoot = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
addpath(repoRoot);
addpath(genpath(fullfile(repoRoot, 'analyses_figaro')));
addpath(genpath(fullfile(repoRoot, 'core')));
addpath(genpath(fullfile(repoRoot, 'utils')));
v2Dir = fullfile(repoRoot, 'analyses_figaro', 'movie_v2');
NewStim = 37;

scripts = {'Make_V1_activity_movie_v2', 'Make_V4_activity_movie_v2', 'Make_IT_activity_movie_v2', ...
           'Make_V1_attention_movie_v2', 'Make_V4_attention_movie_v2', 'Make_IT_attention_movie_v2'};
if ~exist('ONLY', 'var'), ONLY = scripts; end
tmpDir = fullfile(tempdir, 'movie_v2_stim037');
if ~exist(tmpDir, 'dir'), mkdir(tmpDir); end
status = cell(numel(scripts), 1);
for si = 1:numel(scripts)
    if ~ismember(scripts{si}, ONLY), status{si} = 'skipped'; continue; end
    fprintf('\n######## %s (stim %d) ########\n', scripts{si}, NewStim);
    try
        src = fileread(fullfile(v2Dir, [scripts{si} '.m']));
        pat = 'ExampleStimulus\s*=\s*38\s*;';
        assert(~isempty(regexp(src, pat, 'once')), 'ExampleStimulus = 38 not found in %s', scripts{si});
        new = regexprep(src, pat, sprintf('ExampleStimulus = %d;', NewStim), 'once');
        tmpFile = fullfile(tmpDir, sprintf('%s_s%03d.m', scripts{si}, NewStim));
        fid = fopen(tmpFile, 'w'); fwrite(fid, new); fclose(fid);
        runOne(tmpFile);
        status{si} = 'ok';
    catch ME
        status{si} = ['FAILED: ' ME.message];
        fprintf(2, '%s\n', getReport(ME, 'extended', 'hyperlinks', 'off'));
    end
    close all force;
end
fprintf('\n==== movie_v2 stim %d summary ====\n', NewStim);
for si = 1:numel(scripts), fprintf('%-28s %s\n', scripts{si}, status{si}); end

function runOne(p)
run(p);
end
