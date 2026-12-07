%% make_afa_pdf.m
% Assembles attentional-field PNGs into one PDF per monkey.
% Layout: 5 units per page (3 pages), field image left, activity right.
% Output: results/attentional_field/attentional_field_F.pdf  (and _N.pdf)

imgDir = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\attentional_field';

% A4 portrait in inches
pageW = 8.27;   pageH = 11.69;

% Margins and gaps (inches)
marginL  = 0.18;   marginR  = 0.18;
marginT  = 0.18;   marginB  = 0.18;
colGap   = 0.12;   rowGap   = 0.07;
unitsPerPage = 5;

% Image aspect ratios (measured from actual output)
aspField    = 1600 / 1200;   % 1.333
aspActivity = 1281 / 672;    % ~1.906

% Derive row dimensions so both images share the same height
% rowW = fieldW + colGap + actW,  fieldW = h*aspField, actW = h*aspActivity
usableW = pageW - marginL - marginR - colGap;
h_row   = usableW / (aspField + aspActivity);           % row image height (in)
fieldW  = h_row * aspField;
actW    = h_row * aspActivity;

usableH = pageH - marginT - marginB;
totalH  = unitsPerPage * h_row + (unitsPerPage - 1) * rowGap;
% If 5 rows overfill, shrink uniformly
if totalH > usableH
    scale   = usableH / totalH;
    h_row   = h_row   * scale;
    fieldW  = fieldW  * scale;
    actW    = actW    * scale;
    rowGap  = rowGap  * scale;
end

% Normalised axes positions [left bottom width height]
% MATLAB origin is bottom-left; row 1 is the top row on the page.
function pos = row_pos(row, col, pageW, pageH, marginL, marginT, ...
                       fieldW, actW, h_row, colGap, rowGap)
    % row: 1..5 (1 = top)   col: 1 = field, 2 = activity
    top_of_row = pageH - marginT - (row - 1) * (h_row + rowGap);
    bottom     = top_of_row - h_row;
    if col == 1
        left  = marginL;
        width = fieldW;
    else
        left  = marginL + fieldW + colGap;
        width = actW;
    end
    pos = [left/pageW, bottom/pageH, width/pageW, h_row/pageH];
end

for iMonkey = 1:2
    if iMonkey == 1, monkey = 'F'; else, monkey = 'N'; end

    outFile = fullfile(imgDir, sprintf('attentional_field_%s.pdf', monkey));
    if exist(outFile, 'file'), delete(outFile); end

    % Collect field files sorted by rank
    listing  = dir(fullfile(imgDir, sprintf('AFA_%s_rank*_field.png', monkey)));
    [~, ord] = sort({listing.name});
    listing  = listing(ord);
    nUnits   = numel(listing);
    nPages   = ceil(nUnits / unitsPerPage);

    fprintf('\nMonkey %s: %d units, %d pages → %s\n', monkey, nUnits, nPages, outFile);

    for p = 1:nPages
        unitIdx = (p-1)*unitsPerPage + 1 : min(p*unitsPerPage, nUnits);
        nRows   = numel(unitIdx);

        fig = figure('Color', 'w', 'Units', 'inches', ...
            'Position', [1 1 pageW pageH], ...
            'PaperUnits', 'inches', 'PaperSize', [pageW pageH], ...
            'PaperPosition', [0 0 pageW pageH], ...
            'Visible', 'off');

        for r = 1:nRows
            u     = unitIdx(r);
            fName = listing(u).name;
            aName = strrep(fName, '_field.png', '_activity.png');

            imgF = imread(fullfile(imgDir, fName));
            imgA = imread(fullfile(imgDir, aName));

            % Field image (left)
            ax1 = axes('Parent', fig, ...
                'Units', 'normalized', ...
                'Position', row_pos(r, 1, pageW, pageH, marginL, marginT, ...
                                    fieldW, actW, h_row, colGap, rowGap));
            image(ax1, imgF);
            axis(ax1, 'off');  axis(ax1, 'image');

            % Activity image (right)
            ax2 = axes('Parent', fig, ...
                'Units', 'normalized', ...
                'Position', row_pos(r, 2, pageW, pageH, marginL, marginT, ...
                                    fieldW, actW, h_row, colGap, rowGap));
            image(ax2, imgA);
            axis(ax2, 'off');  axis(ax2, 'image');
        end

        drawnow;
        exportgraphics(fig, outFile, 'ContentType', 'image', ...
            'Resolution', 150, 'Append', true);
        close(fig);
        fprintf('  page %d/%d done\n', p, nPages);
    end

    fprintf('Saved: %s\n', outFile);
end

fprintf('\nAll done.\n');
