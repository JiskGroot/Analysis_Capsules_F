%% fig4_projection.m
% Projection of V1 activity onto one example stimulus presentation
% (nat_9pos4), as for the lines set: every V1 site with a mapped RF
% contributes one point per stimulus geometry (array x rotation x position;
% the attend-monkey and attend-crocodile images share one geometry). The RF
% centre is mapped into the example stimulus through the poses of the
% animals (fig4_proj_geometry.m):
%   ANCHOR = 'monkey' : through the monkey pose; the monkey of every
%            stimulus lands on the example monkey, and the crocodile of
%            every stimulus is mapped the same way and drawn as a faint
%            shape (where the crocodile was relative to the monkey);
%   ANCHOR = 'object' : RFs on the crocodile through the crocodile pose,
%            RFs on the monkey through the monkey pose, background RFs
%            through the pose of the nearer animal (as the arms in the
%            lines analysis).
% Values per point and 10-ms bin:
%   attention = normMUA(attend monkey, fg 1) - normMUA(attend crocodile, fg 2)
%   activity  = mean of the two
% Maps: Gaussian kernel average (s.d. KERNEL_PX screen pixels) per time
% window, shown where enough points contribute. Time courses: per site,
% mean over its points on the monkey, on the crocodile and on the
% background (points where the animals overlap are left out: the visible
% image differs between the two conditions there), then mean +- s.e.m.
% across sites.
%
% Inputs (workspace, optional): MONKEYS, ANCHOR, SNR_TH, KERNEL_PX,
%   EXAMPLE (struct, fields N/F = [array rotation position fg]), OUT_DIR
% Needs: fig4_proj_geometry.m, fig4_proj_cache.m outputs
% Output: fig4_projection_<ANCHOR>_<M>.mat

if ~exist('MONKEYS', 'var'),   MONKEYS = 'NF'; end
if ~exist('ANCHOR', 'var'),    ANCHOR = 'monkey'; end
if ~exist('SNR_TH', 'var'),    SNR_TH = 2; end
if ~exist('KERNEL_PX', 'var'), KERNEL_PX = 12; end
if ~exist('EXAMPLE', 'var'),   EXAMPLE = struct('N', [3 90.5 3 1], 'F', [5 25.2 3 1]); end   % as Fig. 4a
if ~exist('OUT_DIR', 'var'),   OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end
B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];

for M = MONKEYS
    Gm = load(fullfile(OUT_DIR, sprintf('fig4_proj_geom_%s.mat', M)));
    G = Gm.G; tpl = Gm.tpl; HX = Gm.HX; HY = Gm.HY;
    D = load(fullfile(OUT_DIR, sprintf('fig4_proj_cache_%s.mat', M)));
    assert(isequal(D.z(:), G.z(:)), 'stimulus order differs between cache and geometry');
    nB = numel(D.tbin);

    rf = fig4_proj_rf(M);                  % RF centre per V1 channel, screen pixels, y up
    use = find(D.SNR_day >= SNR_TH & all(isfinite(rf), 2));
    P0 = rf(use, 1) + 1i * rf(use, 2);

    % example stimulus
    ex = EXAMPLE.(M);
    iEx = find(G.array == ex(1) & abs(G.angle - ex(2)) < 0.06 & G.pos == ex(3) & G.fg == ex(4), 1);
    assert(~isempty(iEx), 'example stimulus not found');
    poseM = @(i) struct('a', G.aM(i), 'b', G.bM(i), 'r', G.refl(i));
    poseC = @(i) struct('a', G.aC(i), 'b', G.bC(i), 'r', false);
    exM = poseM(iEx); exC = poseC(iEx);
    exMonk = fwd(tpl.wM, exM); exCroc = fwd(tpl.wC, exC);

    % geometries with both attention conditions
    key = [G.array, round(G.angle * 100), G.pos];
    [geo, ~, gk] = unique(key, 'rows');
    X = []; Reg = []; Site = []; Att = []; Act = []; crocs = {};
    for g = 1:size(geo, 1)
        i1 = find(gk == g & G.fg == 1); i2 = find(gk == g & G.fg == 2);
        if isempty(i1) || isempty(i2) || D.nTr(i1) == 0 || D.nTr(i2) == 0, continue; end
        pm = poseM(i1); pc = poseC(i1);
        monkS = fwd(tpl.wM, pm); crocS = fwd(tpl.wC, pc);           % this stimulus, screen
        onM = inpolygon(real(P0), imag(P0), real(monkS), imag(monkS));
        onC = inpolygon(real(P0), imag(P0), real(crocS), imag(crocS));
        reg = zeros(size(P0)); reg(onM & ~onC) = 1; reg(onC & ~onM) = 2; reg(onM & onC) = 3;
        switch ANCHOR
            case 'monkey'
                Pex = fwd(inv_(P0, pm), exM);
                crocs{end + 1} = fwd(inv_(crocS, pm), exM); %#ok<SAGROW>
            case 'object'
                dM = minDist(P0, monkS); dC = minDist(P0, crocS);
                viaC = reg == 2 | (reg == 0 & dC < dM);
                Pex = fwd(inv_(P0, pm), exM);
                Pex(viaC) = fwd(inv_(P0(viaC), pc), exC);
        end
        a1 = squeeze(double(D.stimMean(use, i1, :))); a2 = squeeze(double(D.stimMean(use, i2, :)));
        X = [X; Pex]; Reg = [Reg; reg]; Site = [Site; use(:)]; %#ok<AGROW>
        Att = [Att; a1 - a2]; Act = [Act; (a1 + a2) / 2]; %#ok<AGROW>
    end
    fprintf('\nmonkey %s (%s anchor): %d sites, %d geometries, %d points (monkey %d, crocodile %d, overlap %d, background %d)\n', ...
        M, ANCHOR, numel(use), numel(unique(gk)), numel(X), sum(Reg == 1), sum(Reg == 2), sum(Reg == 3), sum(Reg == 0));

    % per-site time courses by region
    regNames = {'background', 'monkey', 'crocodile'};
    tc = struct();
    for k = 0:2
        r = Reg == k;
        [us, ~, si] = unique(Site(r));
        A = zeros(numel(us), nB);
        for b = 1:nB, A(:, b) = accumarray(si, Att(r, b), [], @mean); end
        tc.(regNames{k + 1}) = A;
    end
    inW = D.tbin >= 200 & D.tbin <= 500;
    for k = 1:3
        A = tc.(regNames{k});
        x = mean(A(:, inW), 2);
        fprintf('  %-10s %3d sites: attention 200-500 ms %+.3f +- %.3f (s.e.m.), P = %.2g\n', regNames{k}, ...
            size(A, 1), mean(x), std(x) / sqrt(numel(x)), signrank(x));
    end

    exImg = imread([B '_stims' filesep 'monkey' M filesep '9pos_nat' filesep sprintf('%03d.bmp', G.z(iEx))]);
    save(fullfile(OUT_DIR, sprintf('fig4_projection_%s_%s.mat', ANCHOR, M)), 'X', 'Reg', 'Site', 'Att', 'Act', ...
        'crocs', 'tc', 'exImg', 'exMonk', 'exCroc', 'HX', 'HY', 'KERNEL_PX', 'SNR_TH', 'use', 'ANCHOR', 'iEx', '-v7.3');
    tbin = D.tbin; %#ok<NASGU>
    save(fullfile(OUT_DIR, sprintf('fig4_projection_%s_%s.mat', ANCHOR, M)), 'tbin', '-append');
end

function p = fwd(w, ps)
if ps.r, w = conj(w); end
p = ps.a * w + ps.b;
end

function w = inv_(p, ps)
w = (p - ps.b) / ps.a;
if ps.r, w = conj(w); end
end

function d = minDist(p, poly)
d = min(abs(p(:) - poly(:).'), [], 2);
end
