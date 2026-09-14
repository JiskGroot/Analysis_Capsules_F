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

    if ~isvalid(fig), continue; end

    % Expand to at least 14 inches wide before saving (prevents text overlap).
    set(fig, 'Units', 'inches');
    curPos = get(fig, 'Position');
    targetW = max(curPos(3), 14);
    if curPos(3) < targetW
        set(fig, 'Position', [curPos(1), curPos(2), targetW, curPos(4) * (targetW / curPos(3))]);
        drawnow('nocallbacks');
    end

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
