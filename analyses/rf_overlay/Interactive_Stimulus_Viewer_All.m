% Interactive_Stimulus_Viewer_All.m  —  Nilson line dataset
%
% Shows the 1024x768 stimulus screen with V1, V4 and IT RF centres.
%
% Controls:
%   ← / ↓   previous stimulus
%   → / ↑   next stimulus
%   1        toggle V1 RFs
%   2        toggle V4 RFs
%   3        toggle IT RFs
%   Q / Esc  quit

cfg = config();
cd(cfg.repoRoot);

chanV1 = 1:512;
chanV4 = 513:768;
chanIT = 769:1024;
rfFile = fullfile(cfg.matDir, 'THINGS_RF1s_N.mat');

% ---- Load data ----------------------------------------------------------
tallPath  = fullfile(cfg.matDir, 'Tall_V4_lines_N.mat');
assert(exist(tallPath,'file')==2, 'Run Line_Stimuli_V4.m first: %s', tallPath);

Stall     = load(tallPath, 'ALLCOORDS', 'RTAB384');
ALLCOORDS = Stall.ALLCOORDS;
RTAB384   = Stall.RTAB384;
rfData    = load(rfFile, 'all_centrex', 'all_centrey');

x_all = rfData.all_centrex(:);
y_all = rfData.all_centrey(:);
nRF   = numel(x_all);

W = 1024; H = 768;
toPx = @(q) [q(1)+W/2, H/2-q(2)];

cV1i = chanV1(:);  cV1i = cV1i(cV1i <= nRF);
cV4i = chanV4(:);  cV4i = cV4i(cV4i <= nRF);
cITi = chanIT(:);  cITi = cITi(cITi <= nRF);

xV1 = x_all(cV1i)+W/2;  yV1 = H/2 - y_all(cV1i);
xV4 = x_all(cV4i)+W/2;  yV4 = H/2 - y_all(cV4i);
xIT = x_all(cITi)+W/2;  yIT = H/2 - y_all(cITi);

inV1 = xV1>=1 & xV1<=W & yV1>=1 & yV1<=H;
inV4 = xV4>=1 & xV4<=W & yV4>=1 & yV4<=H;
inIT = xIT>=1 & xIT<=W & yIT>=1 & yIT<=H;

fprintf('V1: %d  V4: %d  IT: %d RFs within screen\n', nnz(inV1), nnz(inV4), nnz(inIT));

% ---- Pre-extract stimulus geometry --------------------------------------
nStim = numel(fieldnames(ALLCOORDS));
geo   = repmat(struct('s',[],'tT',[],'tD',[],'w',0), nStim, 1);
for k = 1:nStim
    fn = sprintf('stim_%d', k);
    if ~isfield(ALLCOORDS, fn), continue; end
    geo(k).s  = toPx(double(ALLCOORDS.(fn).s(:))');
    geo(k).tT = toPx(double(ALLCOORDS.(fn).t_fig(:))');
    geo(k).tD = toPx(double(ALLCOORDS.(fn).t_back(:))');
    geo(k).w  = double(RTAB384(k, 7));
end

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
set(ax,'Color',[0.48 0.48 0.48],'XColor','none','YColor','none');

fill(ax,[0.5 W+0.5 W+0.5 0.5],[0.5 0.5 H+0.5 H+0.5],[0.48 0.48 0.48],'EdgeColor','none');
rectangle(ax,'Position',[0.5 0.5 W H],'EdgeColor',[0.75 0.75 0.75],'LineWidth',1.5);
plot(ax,[W/2-20 W/2+20],[H/2 H/2],'w-','LineWidth',2.2);
plot(ax,[W/2 W/2],[H/2-20 H/2+20],'w-','LineWidth',2.2);

hGC   = patch(ax, nan, nan, [0.85 0.85 0.85], 'EdgeColor','none');
hTipT = patch(ax, nan, nan, [1.0 0.85 0.0],   'EdgeColor','none');
hTipD = patch(ax, nan, nan, [0.7 0.20 1.0],   'EdgeColor','none');
hT    = patch(ax, nan, nan, [1.0 0.85 0.0],   'EdgeColor','none');
hD    = patch(ax, nan, nan, [0.7 0.20 1.0],   'EdgeColor','none');

cV1 = [0.20 0.55 1.00];
cV4 = [0.15 0.80 0.35];
cIT = [1.00 0.42 0.10];
hRF_V1 = scatter(ax, xV1(inV1), yV1(inV1), 20, cV1, 'filled', ...
    'MarkerFaceAlpha',0.70,'MarkerEdgeColor','k','MarkerEdgeAlpha',0.20);
hRF_V4 = scatter(ax, xV4(inV4), yV4(inV4), 20, cV4, 'filled', ...
    'MarkerFaceAlpha',0.70,'MarkerEdgeColor','k','MarkerEdgeAlpha',0.20);
hRF_IT = scatter(ax, xIT(inIT), yIT(inIT), 20, cIT, 'filled', ...
    'MarkerFaceAlpha',0.60,'MarkerEdgeColor','k','MarkerEdgeAlpha',0.20);

hTit = title(ax, '', 'Color','w','FontSize',11,'Interpreter','none');

uicontrol(fig,'Style','text','Units','pixels', ...
    'Position',[0 2 W+2*margin 22], ...
    'String','← → navigate     1 V1     2 V4     3 IT     Q quit', ...
    'ForegroundColor',[0.75 0.75 0.75],'BackgroundColor',[0.25 0.25 0.25], ...
    'FontSize',9,'HorizontalAlignment','center');

% ---- State --------------------------------------------------------------
cur   = 1;
visV1 = true;
visV4 = true;
visIT = true;

% draw first stimulus
redraw(ax, geo, cur, nStim, hT, hD, hGC, hTipT, hTipD, hTit);

% ---- Main loop ----------------------------------------------------------
while ishandle(fig)
    waitforbuttonpress;
    if ~ishandle(fig), break; end

    key = get(fig, 'CurrentKey');
    switch key
        case {'rightarrow','uparrow'}
            cur = min(cur + 1, nStim);
            redraw(ax, geo, cur, nStim, hT, hD, hGC, hTipT, hTipD, hTit);

        case {'leftarrow','downarrow'}
            cur = max(cur - 1, 1);
            redraw(ax, geo, cur, nStim, hT, hD, hGC, hTipT, hTipD, hTit);

        case '1'
            visV1 = ~visV1;
            if visV1, set(hRF_V1,'Visible','on'); else, set(hRF_V1,'Visible','off'); end

        case '2'
            visV4 = ~visV4;
            if visV4, set(hRF_V4,'Visible','on'); else, set(hRF_V4,'Visible','off'); end

        case '3'
            visIT = ~visIT;
            if visIT, set(hRF_IT,'Visible','on'); else, set(hRF_IT,'Visible','off'); end

        case {'q','escape'}
            close(fig);
            break;
    end
end

% =========================================================================
% Redraw stimulus geometry
% =========================================================================
function redraw(ax, geo, k, nStim, hT, hD, hGC, hTipT, hTipD, hTit)
g = geo(k);
if isempty(g.s)
    set(hTit,'String', sprintf('Stim %d / %d  — no geometry', k, nStim));
    return
end
hw = g.w / 2;

[px,py] = thick_rect(g.s, g.tT, hw);
set(hT, 'XData', px, 'YData', py);

[px,py] = thick_rect(g.s, g.tD, hw);
set(hD, 'XData', px, 'YData', py);

[px,py] = half_cap(g.s, g.tT, hw);
set(hTipT, 'XData', px, 'YData', py);

[px,py] = half_cap(g.s, g.tD, hw);
set(hTipD, 'XData', px, 'YData', py);

[px,py] = circ(g.s, hw*1.3);
set(hGC, 'XData', px, 'YData', py);

set(hTit,'String', sprintf('Stim %d / %d     width = %.0f px     arm_T = %.0f px     arm_D = %.0f px', ...
    k, nStim, g.w, norm(g.tT-g.s), norm(g.tD-g.s)));
drawnow;
end

% =========================================================================
% Geometry helpers
% =========================================================================
function [px,py] = thick_rect(A, B, hw)
d = B - A;  L = norm(d);
if L < 1e-9, px = nan(5,1); py = nan(5,1); return; end
u = d/L;  n = [-u(2), u(1)];
c = [A+hw*n; B+hw*n; B-hw*n; A-hw*n; A+hw*n];
px = c(:,1);  py = c(:,2);
end

function [px,py] = half_cap(root, tip, hw, nPts)
if nargin < 4, nPts = 20; end
d = tip - root;  L = norm(d);
if L < 1e-9, px = nan; py = nan; return; end
u = d/L;
th = linspace(atan2(u(2),u(1)) - pi/2, atan2(u(2),u(1)) + pi/2, nPts);
px = tip(1) + hw*cos(th(:));
py = tip(2) + hw*sin(th(:));
end

function [px,py] = circ(centre, r, nPts)
if nargin < 3, nPts = 36; end
th = linspace(0, 2*pi, nPts+1);
px = centre(1) + r*cos(th(:));
py = centre(2) + r*sin(th(:));
end
