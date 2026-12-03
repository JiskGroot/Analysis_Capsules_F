function ms_letter(f, ax, letter, S, dx, dy)
% Bold panel letter just above-left of an axes.
if nargin < 5, dx = 0.035; end
if nargin < 6, dy = 0.03; end
p = ax.Position;
annotation(f, 'textbox', [p(1) - dx, p(2) + p(4) + dy - 0.03, 0.03, 0.04], 'String', letter, ...
    'EdgeColor', 'none', 'FontName', S.font, 'FontSize', 13, 'FontWeight', 'bold', 'Color', S.ink, ...
    'VerticalAlignment', 'bottom');
end
