%% fig4_proj_geometry.m
% Object poses for every nat_9pos4 stimulus (make_randatab_shapes_nat_9pos.m):
%   crocodile (class 1, the object at the stepped RF, attended when fg = 2):
%       template rotated, scaled and shifted, so its two cues (s, t) fix the
%       pose: a similarity transform without reflection.
%   monkey (class 2, attended when fg = 1): procrustes of its template cues
%       onto (s, t2), with or without reflection (chosen by the generator to
%       keep the RF off the monkey); the reflection is recovered here by
%       comparing both candidates with the stimulus image.
% Cues per stimulus are logged in ALLCOORDS (s; t_fig / t_back: fg = 2 ->
% t_fig = crocodile t, t_back = monkey t2; fg = 1 -> the other way round).
% Coordinates: screen pixels, origin at the centre, y up (image row =
% HY - y). Templates (temp_figs.mat) are in the pixel frame of the original
% animal images (_stims/_old/Animals/*_IN_orig.png).
% Transforms as complex maps: screen = a * w + b (no reflection) or
% a * conj(w) + b (reflection), w = x + iy in template coordinates.
%
% Output: <OUT_DIR>/fig4_proj_geom_<M>.mat with table G (one row per
% stimulus number z: array, fg, angle, pos, croc a/b, monkey a/b/refl, IoU)
% and the templates; check image fig4_proj_geom_check_<M>.png.
%
% Inputs (workspace, optional): MONKEYS, OUT_DIR

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];
HX = 1024 / 2; HY = 768 / 2;

for M = MONKEYS
    L = [B 'monkey' M filesep '_logs' filesep];
    tf = load([L 'temp_figs.mat']); tf = tf.temp_figures;
    croc = tf.class1_complexity4; monk = tf.class2_complexity4;
    wC = double(croc.X(:)) + 1i * double(croc.Y(:)); cueC = croc.cues(:, 1) + 1i * croc.cues(:, 2);
    wM = double(monk.X(:)) + 1i * double(monk.Y(:)); cueM = monk.cues(:, 1) + 1i * monk.cues(:, 2);

    % stimulus table and cues; later blocks hold subsets of the same stimuli
    d = dir([L 'RANDTAB_ObjAtt_Shapes_nat_9pos4_monkey' M '_*_B*.mat']);
    A = []; C = struct();
    for k = 1:numel(d)
        R = load(fullfile(d(k).folder, d(k).name));
        [~, iu] = unique(R.RANDTAB(:, 1));
        A = [A; R.RANDTAB(iu, :)]; %#ok<AGROW>
        for f = fieldnames(R.ALLCOORDS)'
            v = R.ALLCOORDS.(f{1});
            if isfield(C, f{1})
                assert(max(abs([C.(f{1}).s C.(f{1}).t_fig] - [v.s v.t_fig])) < 1e-6, 'coords differ for %s', f{1});
            else
                C.(f{1}) = v;
            end
        end
    end
    [~, iu] = unique(A(:, 1)); A = A(iu, :);              % [z array cones fg class angle cc pos]
    nZ = size(A, 1);
    z = A(:, 1); fg = A(:, 4);
    aC = zeros(nZ, 1); bC = aC; aM = aC; bM = aC; refl = false(nZ, 1); iou = zeros(nZ, 2);
    for i = 1:nZ
        v = C.(sprintf('stim_%d', z(i)));
        s = v.s(1) + 1i * v.s(2);
        if fg(i) == 2, tC = v.t_fig; t2 = v.t_back; else, tC = v.t_back; t2 = v.t_fig; end
        tC = tC(1) + 1i * tC(2); t2 = t2(1) + 1i * t2(2);
        % crocodile: cues -> (s, tC), no reflection
        aC(i) = (tC - s) / (cueC(2) - cueC(1)); bC(i) = s - aC(i) * cueC(1);
        % monkey: cues -> (s, t2), both reflections; pick the one matching the image
        I = imread([B '_stims' filesep 'monkey' M filesep '9pos_nat' filesep sprintf('%03d.bmp', z(i))]);
        obj = ~all(abs(double(I) - 127.5) < 3, 3);
        crocMask = toMask(aC(i) * wC + bC(i), HX, HY, size(obj));
        for r = 1:2
            if r == 1, q1 = cueM(1); q2 = cueM(2); else, q1 = conj(cueM(1)); q2 = conj(cueM(2)); end
            a_ = (t2 - s) / (q2 - q1); b_ = s - a_ * q1;
            if r == 1, pM = a_ * wM + b_; else, pM = a_ * conj(wM) + b_; end
            mm = toMask(pM, HX, HY, size(obj)) & ~crocMask;
            iou(i, r) = sum(mm(:) & obj(:)) / max(1, sum(mm(:)));   % fraction of the monkey on object pixels
            if r == 1 || iou(i, 2) > iou(i, 1), aM(i) = a_; bM(i) = b_; refl(i) = r == 2; end
        end
    end
    G = table(z, A(:, 2), fg, A(:, 6), A(:, 8), aC, bC, aM, bM, refl, max(iou, [], 2), min(iou, [], 2), ...
        'VariableNames', {'z', 'array', 'fg', 'angle', 'pos', 'aC', 'bC', 'aM', 'bM', 'refl', 'fitBest', 'fitOther'});
    tpl = struct('wC', wC, 'cueC', cueC, 'wM', wM, 'cueM', cueM);
    save(fullfile(OUT_DIR, sprintf('fig4_proj_geom_%s.mat', M)), 'G', 'tpl', 'HX', 'HY');
    fprintf('monkey %s: %d stimuli; monkey fit on image: best %.2f-%.2f (median %.2f), other %.2f median; reflected %d\n', ...
        M, nZ, min(G.fitBest), max(G.fitBest), median(G.fitBest), median(G.fitOther), sum(G.refl));

    % check: outlines on four stimuli
    fig = figure('Color', 'w', 'Position', [50 50 1600 340]);
    pick = round(linspace(1, nZ, 4));
    for k = 1:4
        i = pick(k);
        I = imread([B '_stims' filesep 'monkey' M filesep '9pos_nat' filesep sprintf('%03d.bmp', z(i))]);
        subplot(1, 4, k); imshow(I); hold on
        pc = aC(i) * wC + bC(i);
        if refl(i), pm = aM(i) * conj(wM) + bM(i); else, pm = aM(i) * wM + bM(i); end
        plot(real(pc) + HX, HY - imag(pc), 'y', 'LineWidth', 1);
        plot(real(pm) + HX, HY - imag(pm), 'c', 'LineWidth', 1);
        title(sprintf('z %d, fg %d, refl %d, fit %.2f', z(i), fg(i), refl(i), G.fitBest(i)));
    end
    exportgraphics(fig, fullfile(OUT_DIR, sprintf('fig4_proj_geom_check_%s.png', M)), 'Resolution', 90);
    close(fig);
end

function m = toMask(p, HX, HY, sz)
p = double(p);
m = poly2mask(real(p) + HX, HY - imag(p), sz(1), sz(2));
end
