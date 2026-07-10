function save_open_figs(outDir)
% Save all open figures as PNG files with guaranteed-unique filenames.
% outDir : destination folder (created if absent)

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
