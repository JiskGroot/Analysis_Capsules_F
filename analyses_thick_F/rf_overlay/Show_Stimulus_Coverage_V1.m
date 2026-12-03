% Show_Stimulus_Coverage_V1.m  —  Figaro thick dataset
%
% Visual coverage plot: overlay the arm geometry of all stimuli presented
% (semi-transparent yellow/purple lines) onto a grey screen, then add V1 RF
% centres on top.  Adapted from RF_on_stim_V1 / AllRFs_AlignBitmaps logic
% but using ALLCOORDS instead of bitmaps.

cfg = config_thick_F();
cd(cfg.repoRoot);

% ---- Load data ---------------------------------------------------------
tallPath = fullfile(cfg.matDir, 'Tall_V1_thick_F.mat');
assert(exist(tallPath,'file')==2, 'Run Line_Stimuli.m first: %s', tallPath);

Stall     = load(tallPath, 'ALLCOORDS', 'ALLTAB');
ALLCOORDS = Stall.ALLCOORDS;
ALLTAB    = Stall.ALLTAB;

rfData   = load(cfg.rfFile, 'all_centrex', 'all_centrey');
x_rf_all = rfData.all_centrex(:);
y_rf_all = rfData.all_centrey(:);

V1range = cfg.chanV1(:);
V1range = V1range(V1range <= numel(x_rf_all));

x_rf_V1 = x_rf_all(V1range);
y_rf_V1 = y_rf_all(V1range);

% ---- Image geometry ---------------------------------------------------
W = 1024; H = 768;
toPx = @(q) [q(1)+W/2, H/2-q(2)];

nStim = numel(fieldnames(ALLCOORDS));
fprintf('Plotting coverage for %d stimuli...\n', nStim);

% ---- RF pixel coordinates (same conversion as rf_table_target_distractor) --
x_px = x_rf_V1 + W/2;
y_px = H/2 - y_rf_V1;
inBounds = x_px>=1 & x_px<=W & y_px>=1 & y_px<=H;

% ---- Figure -----------------------------------------------------------
fig = figure('Color',[0.5 0.5 0.5], 'Position',[50 50 1100 820], ...
    'Name','Visual coverage — all stimuli (Figaro thick)');
ax = axes('Position',[0.04 0.04 0.92 0.92]);
hold(ax,'on');

% Grey background matching stimulus display
fill(ax, [0 W W 0], [0 0 H H], [0.5 0.5 0.5], 'EdgeColor','none');
axis(ax,'ij'); axis(ax,'equal');
xlim(ax,[0 W]); ylim(ax,[0 H]);
set(ax,'Color',[0.5 0.5 0.5],'XColor','none','YColor','none');

% ---- Draw all capsule arm geometries ---------------------------------
cTarg = [1.00 0.85 0.00];   % yellow  (t_fig arm)
cDist = [0.70 0.20 1.00];   % purple  (t_back arm)
lineAlpha = 0.18;
lineW     = 3.5;

for k = 1:nStim
    fName = sprintf('stim_%d', k);
    if ~isfield(ALLCOORDS, fName), continue; end

    s_px  = toPx(double(ALLCOORDS.(fName).s(:))');
    tT_px = toPx(double(ALLCOORDS.(fName).t_fig(:))');
    tD_px = toPx(double(ALLCOORDS.(fName).t_back(:))');
    widPx = double(ALLTAB(k,7));

    % Draw arms as thick semi-transparent lines
    lT = line(ax, [s_px(1) tT_px(1)], [s_px(2) tT_px(2)], ...
        'Color',[cTarg lineAlpha], 'LineWidth', lineW);
    lD = line(ax, [s_px(1) tD_px(1)], [s_px(2) tD_px(2)], ...
        'Color',[cDist lineAlpha], 'LineWidth', lineW);

    % Junction dot
    plot(ax, s_px(1), s_px(2), '.', 'Color',[1 1 1 lineAlpha*1.5], 'MarkerSize', 4);
end

% ---- V1 RF centres ----------------------------------------------------
cV1 = [0.20 0.55 1.00];   % blue
scatter(ax, x_px(inBounds), y_px(inBounds), 22, cV1, 'filled', ...
    'MarkerFaceAlpha', 0.55, 'MarkerEdgeColor','k', 'MarkerEdgeAlpha', 0.20);

% Fixation cross at image centre
cx = W/2; cy = H/2;
plot(ax, [cx-18 cx+18], [cy cy], 'w-', 'LineWidth', 2.5);
plot(ax, [cx cx], [cy-18 cy+18], 'w-', 'LineWidth', 2.5);

% ---- Legend -----------------------------------------------------------
hT  = plot(ax, nan,nan,'-','Color',cTarg,'LineWidth',3.5);
hD  = plot(ax, nan,nan,'-','Color',cDist,'LineWidth',3.5);
hRF = scatter(ax, nan, nan, 22, cV1, 'filled');
legend(ax, [hT hD hRF], ...
    {sprintf('Target arm (t\\_fig), all %d stim', nStim), ...
     'Distractor arm (t\\_back)', ...
     sprintf('V1 RF centres (n=%d)', nnz(inBounds))}, ...
    'TextColor','w','Color',[0.20 0.20 0.20], ...
    'Location','northeast','FontSize',10);

title(ax, sprintf('Stimulus coverage + V1 RF centres — Figaro thick (%d stimuli)', nStim), ...
    'Color','w','FontSize',12,'FontWeight','bold');

% ---- Save -------------------------------------------------------------
outFile = fullfile(cfg.resultsDir, 'stimulus_coverage_V1_thick_F.png');
print(fig, outFile, '-dpng', '-r150');
fprintf('Saved: %s\n', outFile);
