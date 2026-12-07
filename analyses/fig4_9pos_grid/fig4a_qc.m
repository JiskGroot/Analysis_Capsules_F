%% fig4a_qc.m
% Flat time x position view of the Fig. 4a modulation for several variants:
% Paolo's saved v1_signal with his processing (incl. pos 1 := pos 9), and the
% rebuild with all arrays / balanced arrays, array- or channel-weighted.
% Run after fig4a_surface.m has saved the variants listed below.

if ~exist('MONKEY', 'var'),  MONKEY = 'N'; end
if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
CODE_DIR = '\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\';
if MONKEY == 'N', task = 'Shapes_nat_9pos4'; else, task = 'nat_9pos4'; end

% Paolo's processing (growth_cones_9points_3d_surface.m)
O = load(sprintf('\\\\vs03\\vs03-vandc-2\\Object_attention\\Shapes\\monkey%s\\ObjAtt_%s_growth_cones.mat', MONKEY, task));
tbO = double(O.tb(1:size(O.v1_signal, 3)));
mO = zeros(9, numel(tbO));
for fg = 1:2
    s = squeeze(O.v1_signal(:, fg, :)) - mean(O.v1_signal(:, fg, 1:200), 3);
    mO = mO + (2 * fg - 3) * s;
end
mO(1, :) = mO(9, :);
Zf = interp1(1:9, mO, 1:0.1:9, 'pchip');
Zf = reshape(smooth(reshape(Zf', [], 1), 40, 'rlowess'), numel(tbO), [])';
mO = Zf(1:10:end, :);

variants = {'all_array', 'balanced_array', 'balanced_channel'};
panels = {mO};
names = {'Paolo (saved, pos1:=pos9)'};
for v = variants
    f = fullfile(OUT_DIR, sprintf('fig4a_surface_%s_%s.mat', MONKEY, v{1}));
    if ~isfile(f), continue, end
    R = load(f);
    panels{end + 1} = R.modS; %#ok<SAGROW>
    names{end + 1} = sprintf('%s (N=%s)', strrep(v{1}, '_', ', '), mat2str(unique(R.nChan))); %#ok<SAGROW>
    tb = R.tb;
end

cm = load([CODE_DIR 'cmap_3d.mat']);
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 8 * numel(panels) 14]);
tl = tiledlayout(fig, 2, numel(panels), 'TileSpacing', 'compact');
for k = 1:numel(panels)
    t = tb; if k == 1, t = tbO; end
    keep = t >= -100 & t <= 500;
    ax = nexttile(tl, k);
    imagesc(ax, t(keep), 1:9, panels{k}(:, keep));
    colormap(ax, cm.cmap_3d); clim(ax, [-0.15 0.15]);
    title(ax, names{k}, 'FontSize', 8, 'FontWeight', 'normal', 'Interpreter', 'none');
    xlabel(ax, 'Time (ms)'); ylabel(ax, 'Position');
    ax = nexttile(tl, k + numel(panels));
    plot(ax, t(keep), panels{k}(:, keep)'); hold(ax, 'on');
    yline(ax, 0, 'Color', [.78 .78 .78]);
    ylim(ax, [-0.25 0.25]); xlabel(ax, 'Time (ms)'); ylabel(ax, 'Modulation');
    if k == 1, legend(ax, compose('%d', 1:9), 'Location', 'northwest', 'FontSize', 6, 'NumColumns', 3, 'Box', 'off'); end
    colororder(ax, parula(9));
end
exportgraphics(fig, fullfile(OUT_DIR, sprintf('fig4a_qc_%s.png', MONKEY)), 'Resolution', 150);
