function save_open_figs()
% Save all open figures as PNG files with guaranteed-unique filenames
outDir = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig_figaro';

if ~exist(outDir, 'dir')
    mkdir(outDir);
end

figHandles = findall(0, 'Type', 'figure');
timestamp = datestr(now, 'yyyymmdd_HHMMSS');

for i = 1:numel(figHandles)
    fig = figHandles(i);
    figName = get(fig, 'Name');
    if isempty(figName)
        figName = sprintf('figure_%d', fig.Number);
    end
    baseName = matlab.lang.makeValidName(figName);

    fileName = fullfile(outDir, sprintf('%s_%s.png', timestamp, baseName));

    counter = 1;
    while exist(fileName, 'file')
        fileName = fullfile(outDir, sprintf('%s_%s_%d.png', timestamp, baseName, counter));
        counter = counter + 1;
    end

    exportgraphics(fig, fileName, 'Resolution', 300);
end
end
