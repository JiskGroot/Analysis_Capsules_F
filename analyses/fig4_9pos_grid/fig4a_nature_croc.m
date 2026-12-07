%% fig4a_nature_croc.m
% Main version of the 9-position V1 figure: both monkeys in the design
% convention (crocodile attended, crocodile at positions 2-4, as recorded),
% pooled data with the two monkeys weighted equally, and panel d showing
% attended - unattended at each position on each animal per monkey.
% Also prints the animal x monkey interaction:
%   (monkey effect - crocodile effect) in N  minus  the same in F,
%   SE from the two independent hierarchical bootstraps.
% Output: results/fig4/fig4a_nature_croc.pdf / .png, fig4a_interaction.txt

ROWS = struct('src', {'N', 'F', 'EQ'}, ...
    'view', {'crocodile', 'crocodile', ''}, ...
    'views', {[], [], {'crocodile', 'crocodile'}}, ...
    'lab', {'Monkey N', 'Monkey F', 'Monkeys N + F (equal weight)'}, ...
    'stim', {'N', 'F_trueRF', 'N'}, ...
    'zcap', {[-0.3 0.2], [-0.4 0.3], [-0.2 0.2]});
OUT_NAME = 'fig4a_nature_croc';
SHOW_D = true; D_STYLE = 'positions'; KEY_X = 11.6;
fig4a_nature_preferred

% animal x monkey interaction
OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4';
lines_ = {}; MKX = 'NF';
d = zeros(1, 2); s = zeros(1, 2);
for m = 1:2
    L = load(fullfile(OUT_DIR, sprintf('fig4a_final_%s_snrLines.mat', MKX(m))), 'CON', 'con', 'conCI', 'conP');
    j = find(strcmp(L.CON(:, 1), 'Monkey effect - crocodile effect'));
    jc = find(contains(L.CON(:, 1), '(crocodile)')); jm = find(contains(L.CON(:, 1), '(monkey)'));
    jo = 1;
    d(m) = L.con(j); s(m) = diff(L.conCI(j, :)) / 3.92;
    lines_{end + 1} = sprintf(['Monkey %s: object contrast %+.3f [%+.3f %+.3f] P = %.2g; crocodile %+.3f [%+.3f %+.3f] P = %.2g; ' ...
        'monkey %+.3f [%+.3f %+.3f] P = %.2g; monkey - crocodile %+.3f [%+.3f %+.3f] P = %.2g'], MKX(m), ...
        L.con(jo), L.conCI(jo, :), L.conP(jo), L.con(jc), L.conCI(jc, :), L.conP(jc), L.con(jm), L.conCI(jm, :), L.conP(jm), ...
        L.con(j), L.conCI(j, :), L.conP(j)); %#ok<SAGROW>
end
iX = d(1) - d(2); sX = sqrt(sum(s .^ 2)); zX = iX / sX; pX = 2 * normcdf(-abs(zX));
lines_{end + 1} = sprintf('Animal x monkey interaction: %+.3f [%+.3f %+.3f], z = %.2f, P = %.2g', iX, iX - 1.96 * sX, ...
    iX + 1.96 * sX, zX, pX);
fprintf('%s\n', lines_{:});
writelines(string(lines_), fullfile(OUT_DIR, 'fig4a_interaction.txt'));
