function ax = ms_axes(f, pos, S)
% Axes in normalised figure units with the meeting-summary styling.
ax = axes(f, 'Position', pos);
hold(ax, 'on');
set(ax, 'FontName', S.font, 'FontSize', 9, 'TickDir', 'out', 'Box', 'off', ...
    'LineWidth', 0.75, 'XColor', S.ink, 'YColor', S.ink, 'Layer', 'top');
end
