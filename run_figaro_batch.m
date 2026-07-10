% run_figaro_batch.m  — batch runner for Figaro pipeline
% Runs analyses and saves all figures to PNG.

repoRoot = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\Analysis_Capsules-main';
figDir   = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\figaro_figs';

addpath(genpath(repoRoot));
cd(repoRoot);

if ~exist(figDir, 'dir'), mkdir(figDir); end

close all;

fprintf('\n=== Analyse_Line_Stimuli (Figaro) ===\n');
run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Analyse_Line_Stimuli.m'));
save_all_figs(figDir, 'Analyse_Line_Stimuli');

fprintf('\n=== Attention_Line_Stimuli (Figaro) ===\n');
run(fullfile(repoRoot, 'analyses_figaro', 'line_stimuli', 'Attention_Line_Stimuli.m'));
save_all_figs(figDir, 'Attention_Line_Stimuli');

fprintf('\n=== Latency_analysis_color (Figaro) ===\n');
run(fullfile(repoRoot, 'analyses_figaro', 'latency', 'Latency_analysis_color.m'));
save_all_figs(figDir, 'Latency_color');

fprintf('\nDone. Figures saved to: %s\n', figDir);

% -------------------------------------------------------------------------
function save_all_figs(outDir, prefix)
    figs = findall(0, 'Type', 'figure');
    for k = 1:numel(figs)
        f = figs(k);
        name = get(f, 'Name');
        if isempty(strtrim(name))
            name = sprintf('fig%d', get(f, 'Number'));
        end
        name = regexprep(name, '[\\/:*?"<>|]', '_');
        fname = fullfile(outDir, sprintf('%s_%02d_%s.png', prefix, k, name));
        try
            print(f, fname, '-dpng', '-r150');
            fprintf('  saved: %s\n', fname);
        catch ME
            fprintf('  WARN: could not save fig %d: %s\n', get(f,'Number'), ME.message);
        end
    end
    close all;
end
