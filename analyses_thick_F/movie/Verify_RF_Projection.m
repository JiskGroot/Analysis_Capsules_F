% Verify_RF_Projection.m  —  Figaro thick dataset
%
% Diagnostic: pick 5 random source stimuli, show the RF positions on each
% (top row), then project all of them onto the example stimulus (bottom panel)
% using the same along_norm / perp_signed formula as the activity movie.
% Each source stimulus gets its own colour.
%
% Circles   = target-assigned sites
% Diamonds  = distractor-assigned sites

ExampleStimulus = 17;
nSrcStim        = 5;
RandomSeed      = 42;   % change for a different draw

cfg      = config_thick_F();
tallPath = fullfile(cfg.matDir, 'Tall_V1_thick_F.mat');
assert(exist(tallPath,'file')==2, 'Missing %s  —  run Line_Stimuli.m first.', tallPath);

Stall     = load(tallPath);
Tall_V1   = Stall.Tall_V1;
ALLCOORDS = Stall.ALLCOORDS;
ALLTAB    = Stall.ALLTAB;

W = 1024; H = 768;
toPx = @(q) [q(1)+W/2, H/2-q(2)];

% ---- Example stimulus geometry ----------------------------------------
fEx   = sprintf('stim_%d', ExampleStimulus);
s_ex  = toPx(double(ALLCOORDS.(fEx).s(:))');
tT_ex = toPx(double(ALLCOORDS.(fEx).t_fig(:))');
tD_ex = toPx(double(ALLCOORDS.(fEx).t_back(:))');
armT  = norm(tT_ex - s_ex);
armD  = norm(tD_ex - s_ex);
uT    = (tT_ex - s_ex) / armT;
uD    = (tD_ex - s_ex) / armD;
nT    = vp_perp(s_ex, tT_ex, tD_ex);
nD    = vp_perp(s_ex, tD_ex, tT_ex);
imgEx = render_stim_from_ALLCOORDS(ALLCOORDS, ALLTAB, ExampleStimulus);

fprintf('Example stim %d:  arm_T=%.1f px,  arm_D=%.1f px\n', ExampleStimulus, armT, armD);

% ---- V1 site rows -------------------------------------------------------
siteRows = cfg.chanV1(:);
siteRows = siteRows(siteRows <= height(Tall_V1(1).T));

% ---- Select stimuli with >=1 on-arm V1 site  ----------------------------
nStimTotal = numel(Tall_V1);
nOnArm = zeros(nStimTotal,1);
for k = 1:nStimTotal
    asg = string(Tall_V1(k).T.assignment(siteRows));
    nOnArm(k) = nnz(asg=="target" | asg=="distractor");
end
validStims = find(nOnArm > 0 & (1:nStimTotal)' ~= ExampleStimulus);

rng(RandomSeed);
perm     = randperm(numel(validStims));
srcStims = sort(validStims(perm(1:min(nSrcStim, numel(validStims)))));
nSrcStim = numel(srcStims);   % in case fewer than requested were available

fprintf('Source stimuli chosen: %s\n', num2str(srcStims(:)'));

% ---- Colours (one per source stimulus) ----------------------------------
cmap = lines(nSrcStim);

% ---- Figure  (top row: source stims,  bottom: example) ------------------
fig = figure('Color','k', 'Position',[30 30 1380 720], ...
    'Name','RF Projection Verification');

tl = tiledlayout(2, nSrcStim, 'TileSpacing','compact', 'Padding','compact');
title(tl, sprintf('RF projection verification  —  example stim %d', ExampleStimulus), ...
    'Color','w', 'FontSize',12);

% ---- Top row: RF centres on each source stimulus ------------------------
for si = 1:nSrcStim
    stimNum = srcStims(si);
    ax = nexttile(si);

    img = render_stim_from_ALLCOORDS(ALLCOORDS, ALLTAB, stimNum);
    imshow(img, 'Parent', ax);  hold(ax,'on');
    axis(ax,'ij');
    set(ax,'XColor','none','YColor','none');

    T   = Tall_V1(stimNum).T(siteRows, :);
    asg = string(T.assignment);

    idxT = (asg=="target")     & ~isnan(T.x_px);
    idxD = (asg=="distractor") & ~isnan(T.x_px);

    if any(idxT)
        scatter(ax, T.x_px(idxT), T.y_px(idxT), 45, cmap(si,:), ...
            'o', 'filled', 'MarkerFaceAlpha',0.85, 'LineWidth',0.5);
    end
    if any(idxD)
        scatter(ax, T.x_px(idxD), T.y_px(idxD), 45, cmap(si,:), ...
            'd', 'filled', 'MarkerFaceAlpha',0.85, 'LineWidth',0.5);
    end

    xlim(ax,[1 W]);  ylim(ax,[1 H]);
    title(ax, sprintf('Stim %d  (T=%d, D=%d)', stimNum, nnz(idxT), nnz(idxD)), ...
        'Color', cmap(si,:), 'FontSize', 9);

    % Print along_norm range for these sites
    idxTn = (asg=="target")     & ~isnan(T.along_norm);
    idxDn = (asg=="distractor") & ~isnan(T.along_norm);
    if any(idxTn)
        an = T.along_norm(idxTn);
        fprintf('Stim %3d  target  along_norm [%.3f, %.3f],  perp_signed [%.1f, %.1f] px\n', ...
            stimNum, min(an), max(an), min(T.perp_signed(idxTn)), max(T.perp_signed(idxTn)));
    end
    if any(idxDn)
        an = T.along_norm(idxDn);
        fprintf('Stim %3d  distr   along_norm [%.3f, %.3f],  perp_signed [%.1f, %.1f] px\n', ...
            stimNum, min(an), max(an), min(T.perp_signed(idxDn)), max(T.perp_signed(idxDn)));
    end
end

% ---- Bottom row: all source stims projected onto example ----------------
axEx = nexttile(nSrcStim+1, [1 nSrcStim]);
imshow(imgEx, 'Parent', axEx);  hold(axEx,'on');
axis(axEx,'ij');
set(axEx,'XColor','none','YColor','none');

legHandles = gobjects(nSrcStim,1);

for si = 1:nSrcStim
    stimNum = srcStims(si);
    T   = Tall_V1(stimNum).T(siteRows, :);
    asg = string(T.assignment);

    idxT = (asg=="target")     & ~isnan(T.along_norm);
    idxD = (asg=="distractor") & ~isnan(T.along_norm);

    if any(idxT)
        along = T.along_norm(idxT) * armT;
        perp  = T.perp_signed(idxT);
        pT    = s_ex + along .* uT + perp .* nT;
        h = scatter(axEx, pT(:,1), pT(:,2), 55, cmap(si,:), ...
            'o', 'filled', 'MarkerFaceAlpha',0.85);
        legHandles(si) = h;
    end
    if any(idxD)
        along = T.along_norm(idxD) * armD;
        perp  = T.perp_signed(idxD);
        pD    = s_ex + along .* uD + perp .* nD;
        h2 = scatter(axEx, pD(:,1), pD(:,2), 55, cmap(si,:), ...
            'd', 'filled', 'MarkerFaceAlpha',0.85);
        if ~isvalid(legHandles(si))
            legHandles(si) = h2;
        end
    end
end

% Mark the example junction and arm tips
scatter(axEx, s_ex(1),  s_ex(2),  120, 'w', 'x', 'LineWidth', 2);
scatter(axEx, tT_ex(1), tT_ex(2), 100, 'w', '^', 'filled');
scatter(axEx, tD_ex(1), tD_ex(2), 100, 'w', 'v', 'filled');
text(axEx, s_ex(1)+8,  s_ex(2),  's',   'Color','w','FontSize',9);
text(axEx, tT_ex(1)+8, tT_ex(2), 't\_fig', 'Color','w','FontSize',9);
text(axEx, tD_ex(1)+8, tD_ex(2), 't\_back','Color','w','FontSize',9);

xlim(axEx,[1 W]);  ylim(axEx,[1 H]);
title(axEx, sprintf('Projected onto stim %d  |  ○ target   ◇ distractor', ExampleStimulus), ...
    'Color','w','FontSize',10);

% Legend: one invisible dot per colour
legLabels = cell(nSrcStim,1);
legDots   = gobjects(nSrcStim,1);
for si = 1:nSrcStim
    legDots(si)   = scatter(axEx, nan, nan, 50, cmap(si,:), 'o', 'filled');
    legLabels{si} = sprintf('Stim %d', srcStims(si));
end
legend(axEx, legDots, legLabels, ...
    'TextColor','w', 'Color',[0.12 0.12 0.12], 'Location','best', 'FontSize',9);

% ---- Helper: perpendicular toward other arm ----------------------------
function n = vp_perp(s_px, t_arm, t_other)
v = t_arm - s_px;  u = v / norm(v);
w = t_other - s_px;
w_perp = w - dot(w,u)*u;
n = w_perp / norm(w_perp);
end
