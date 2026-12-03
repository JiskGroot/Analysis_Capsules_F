function ms_save(f, S, name)
% PNG (300 dpi) + vector PDF of a meeting-summary figure.
set(f, 'PaperUnits', 'centimeters', 'PaperPositionMode', 'auto', 'InvertHardcopy', 'off', 'Renderer', 'painters');
pos = get(f, 'Position');
set(f, 'PaperSize', pos(3:4));
print(f, fullfile(S.outDir, [name '.png']), '-dpng', '-r300');
print(f, fullfile(S.outDir, [name '.pdf']), '-dpdf', '-painters');
end
