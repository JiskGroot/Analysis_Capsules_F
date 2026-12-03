% Interactive_Stimulus_Viewer_Switch.m  —  Figaro thick dataset
%
% Shows the 1024x768 stimulus screen with RF centres for one brain area at
% a time. Switch area with 1/2/3; navigate stimuli with arrow keys.
% Stimulus bitmap rendered by render_stim_from_ALLCOORDS (same method as
% line_stimuli scripts) so the displayed image exactly matches the analysis.
%
% Controls:
%   ← / ↓   previous stimulus
%   → / ↑   next stimulus
%   1        show V1 RFs  (blue)
%   2        show V4 RFs  (green)
%   3        show IT RFs  (orange)
%   Q / Esc  quit

cfg = config_thick_F();
cd(cfg.repoRoot);

% ---- Load data ----------------------------------------------------------
Stall     = load(fullfile(cfg.matDir, 'Tall_V1_thick_F.mat'), 'ALLCOORDS', 'ALLTAB');
ALLCOORDS = Stall.ALLCOORDS;
ALLTAB    = Stall.ALLTAB;
rfData    = load(cfg.rfFile, 'all_centrex', 'all_centrey');

x_all = rfData.all_centrex(:);
y_all = rfData.all_centrey(:);
nRF   = numel(x_all);

W = 1024; H = 768;

chanV1 = cfg.chanV1(:);  chanV1 = chanV1(chanV1 <= nRF);
chanV4 = cfg.chanV4(:);  chanV4 = chanV4(chanV4 <= nRF);
chanIT = cfg.chanIT(:);  chanIT = chanIT(chanIT <= nRF);

xV1 = x_all(chanV1)+W/2;  yV1 = H/2 - y_all(chanV1);
xV4 = x_all(chanV4)+W/2;  yV4 = H/2 - y_all(chanV4);
xIT = x_all(chanIT)+W/2;  yIT = H/2 - y_all(chanIT);

inV1 = xV1>=1 & xV1<=W & yV1>=1 & yV1<=H;
inV4 = xV4>=1 & xV4<=W & yV4>=1 & yV4<=H;
inIT = xIT>=1 & xIT<=W & yIT>=1 & yIT<=H;

fprintf('V1: %d  V4: %d  IT: %d RFs within screen\n', nnz(inV1), nnz(inV4), nnz(inIT));

nStim = numel(fieldnames(ALLCOORDS));

% ---- Build figure -------------------------------------------------------
margin = 50;
fig = figure('Color',[0.25 0.25 0.25], ...
    'Position',[30 30 W+2*margin H+2*margin+40], ...
    'Name','Stimulus viewer  |  ← → navigate  |  1=V1  2=V4  3=IT  |  Q quit', ...
    'NumberTitle','off');

ax = axes('Units','pixels', 'Position',[margin margin+30 W H]);
hold(ax,'on');
axis(ax,'ij');
xlim(ax,[0.5 W+0.5]);  ylim(ax,[0.5 H+0.5]);
set(ax,'XColor','none','YColor','none');

% Stimulus image — updated each keypress via CData
initImg = repmat(reshape([128 128 128]/255, 1, 1, 3), H, W, 1);
hImg = image(ax, initImg);

% RF scatter layers — all pre-created, only one visible at a time
cV1 = [0.20 0.55 1.00];
cV4 = [0.15 0.80 0.35];
cIT = [1.00 0.42 0.10];
hRF_V1 = scatter(ax, xV1(inV1), yV1(inV1), 22, cV1, 'filled', ...
    'MarkerFaceAlpha',0.70,'MarkerEdgeColor','k','MarkerEdgeAlpha',0.20);
hRF_V4 = scatter(ax, xV4(inV4), yV4(inV4), 22, cV4, 'filled', ...
    'MarkerFaceAlpha',0.70,'MarkerEdgeColor','k','MarkerEdgeAlpha',0.20, ...
    'Visible','off');
hRF_IT = scatter(ax, xIT(inIT), yIT(inIT), 22, cIT, 'filled', ...
    'MarkerFaceAlpha',0.60,'MarkerEdgeColor','k','MarkerEdgeAlpha',0.20, ...
    'Visible','off');

hTit = title(ax, '', 'Color','w','FontSize',11,'Interpreter','none');

uicontrol(fig,'Style','text','Units','pixels', ...
    'Position',[0 2 W+2*margin 22], ...
    'String','← → navigate     1 V1     2 V4     3 IT     Q quit', ...
    'ForegroundColor',[0.75 0.75 0.75],'BackgroundColor',[0.25 0.25 0.25], ...
    'FontSize',9,'HorizontalAlignment','center');

% ---- State --------------------------------------------------------------
cur       = 1;
curArea   = 1;   % 1=V1, 2=V4, 3=IT
areaNames = {'V1','V4','IT'};

redraw(ax, hImg, ALLCOORDS, ALLTAB, cur, nStim, hTit, curArea, areaNames);

% ---- Main loop ----------------------------------------------------------
while ishandle(fig)
    waitforbuttonpress;
    if ~ishandle(fig), break; end

    key = get(fig, 'CurrentKey');
    switch key
        case {'rightarrow','uparrow'}
            cur = min(cur + 1, nStim);
            redraw(ax, hImg, ALLCOORDS, ALLTAB, cur, nStim, hTit, curArea, areaNames);

        case {'leftarrow','downarrow'}
            cur = max(cur - 1, 1);
            redraw(ax, hImg, ALLCOORDS, ALLTAB, cur, nStim, hTit, curArea, areaNames);

        case '1'
            curArea = 1;
            set(hRF_V1,'Visible','on');
            set(hRF_V4,'Visible','off');
            set(hRF_IT,'Visible','off');
            redraw(ax, hImg, ALLCOORDS, ALLTAB, cur, nStim, hTit, curArea, areaNames);

        case '2'
            curArea = 2;
            set(hRF_V1,'Visible','off');
            set(hRF_V4,'Visible','on');
            set(hRF_IT,'Visible','off');
            redraw(ax, hImg, ALLCOORDS, ALLTAB, cur, nStim, hTit, curArea, areaNames);

        case '3'
            curArea = 3;
            set(hRF_V1,'Visible','off');
            set(hRF_V4,'Visible','off');
            set(hRF_IT,'Visible','on');
            redraw(ax, hImg, ALLCOORDS, ALLTAB, cur, nStim, hTit, curArea, areaNames);

        case {'q','escape'}
            close(fig);
            break;
    end
end

% =========================================================================
function redraw(ax, hImg, ALLCOORDS, ALLTAB, k, nStim, hTit, curArea, areaNames) %#ok<INUSL>
fn = sprintf('stim_%d', k);
if ~isfield(ALLCOORDS, fn)
    set(hTit,'String', sprintf('[%s]  Stim %d / %d  — no geometry', areaNames{curArea}, k, nStim));
    return
end

img = render_stim_from_ALLCOORDS(ALLCOORDS, ALLTAB, k);
set(hImg, 'CData', img);

s     = double(ALLCOORDS.(fn).s(:)');
tFig  = double(ALLCOORDS.(fn).t_fig(:)');
tBack = double(ALLCOORDS.(fn).t_back(:)');
w     = double(ALLTAB(k, 7));

set(hTit,'String', sprintf('[%s]  Stim %d / %d     width = %.0f px     arm_T = %.0f px     arm_D = %.0f px', ...
    areaNames{curArea}, k, nStim, w, norm(tFig - s), norm(tBack - s)));
drawnow;
end
