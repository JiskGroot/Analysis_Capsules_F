%% afa_coverage_subsets_run.m
% Re-run the AFA (afa_pub_figure.m) on unit subsets defined by RF-coverage balance
% (afa_coverage_classes.m): all units with a THINGS RF, the balanced ones (RF near
% fixation, target equally often in the RF when it faces preferred vs away), and the rest.
% Outputs: <resultsDir>/attentional_field/pub_<tag>/
cfg0 = config();
C = load(fullfile(cfg0.resultsDir, 'attentional_field', 'pub', 'coverage_classes', 'coverage_classes.mat'), 'C').C;
SETS = {'rf_all',        [C.monkey C.chan]; ...
        'cov_balanced',  [C.monkey(C.class == "balanced") C.chan(C.class == "balanced")]; ...
        'cov_offcentre', [C.monkey(C.class ~= "balanced") C.chan(C.class ~= "balanced")]};
for iSet = 1:size(SETS, 1)
    clearvars -except SETS iSet
    AFA_TAG = SETS{iSet, 1};  AFA_KEEP = SETS{iSet, 2};
    fprintf('\n==== %s (%d units) ====\n', AFA_TAG, size(AFA_KEEP, 1));
    run(fullfile(fileparts(mfilename('fullpath')), 'afa_pub_figure.m'));
end
