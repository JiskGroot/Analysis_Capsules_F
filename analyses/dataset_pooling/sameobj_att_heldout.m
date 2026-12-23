%% sameobj_att_heldout.m
% How much does selecting sites on their attention effect (sameobj_att_sites.m)
% inflate that effect? Trials are split at random in two halves within every
% picture x condition; sites are selected on one half and the late T - D of
% those sites is measured on the same half (circular) and on the other half
% (held out). Mean over NSPLIT splits and both directions, site means, N+F =
% mean of the monkeys. Output: sameobj_att_heldout[_<pool>].txt/.mat
% Inputs (workspace, optional): POOLS_RUN, NSPLIT
if ~exist('POOLS_RUN', 'var'), POOLS_RUN = {'grey', 'city', 'jungle'}; end
if ~exist('NSPLIT', 'var'), NSPLIT = 20; end
FIG = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling\sameobj'; CACHE = fullfile(FIG, 'cache');
POOL.grey = {'comp_nat', 'nat_9pos4'};
POOL.city = {'comp_back100', 'comp_half', 'back_grid4', 'back_grid_half_NEW1'};
POOL.jungle = {'comp_back100_jungle', 'comp_half_jungle'};
AREAS = {'V1', 'V4', 'IT'}; LOGP = ''; if numel(POOLS_RUN) == 1, LOGP = ['_' POOLS_RUN{1}]; end
fid = fopen(fullfile(FIG, ['sameobj_att_heldout' LOGP '.txt']), 'w'); HO = struct();
for ip = 1:numel(POOLS_RUN)
    pool = POOLS_RUN{ip}; SETS = POOL.(pool); nK = numel(SETS); R = nan(3, 2, 3);   % area x monkey x [same half, other half, n sites]
    for im = 1:2
        M = 'NF'; M = M(im); D = cell(1, nK);
        for k = 1:nK, L = load(fullfile(CACHE, sprintf('obs_%s_%s.mat', M, SETS{k})), 'Dk'); D{k} = L.Dk; end
        area = zeros(1024, 1);
        for k = 1:nK, s = D{k}.site; area(s.ch) = s.area; end
        rng(7 + im); acc = nan(NSPLIT, 2, 3, 3);
        for sp = 1:NSPLIT
            h = cell(1, nK);
            for k = 1:nK
                ts = D{k}.ts(:); [~, o] = sortrows([ts rand(numel(ts), 1)]); st = ts(o);
                first = [true; diff(st) ~= 0]; id = (1:numel(ts))'; pos = id - cummax(id .* first);
                flip = rand(D{k}.nS, 1) > 0.5; h{k} = false(numel(ts), 1); h{k}(o) = xor(mod(pos, 2) == 0, flip(st));
            end
            hc = cellfun(@(x) ~x, h, 'UniformOutput', false); H = {h, hc};
            E = cell(1, 2); A = cell(1, 2);
            for q = 1:2, A{q} = sameobj_att_sites(D, [], [], H{q}); E{q} = site_means(D, H{q}); end
            for q = 1:2
                for a = 1:3
                    c = A{q}.sig & area == a & isfinite(E{1}) & isfinite(E{2});
                    acc(sp, q, a, :) = [mean(E{q}(c)) mean(E{3 - q}(c)) sum(c)];
                end
            end
        end
        R(:, im, :) = squeeze(mean(mean(acc, 1, 'omitnan'), 2, 'omitnan'));
    end
    HO.(pool) = R;
    for a = 1:3
        m = squeeze(mean(R(a, :, 1:2), 2));
        fprintf(fid, '%-6s %s: selected half N %+.3f F %+.3f NF %+.3f | held-out half N %+.3f F %+.3f NF %+.3f | inflation x%.2f | sites per half N %.0f F %.0f\n', pool, AREAS{a}, ...
            R(a, 1, 1), R(a, 2, 1), m(1), R(a, 1, 2), R(a, 2, 2), m(2), m(1) / m(2), R(a, 1, 3), R(a, 2, 3));
    end
end
fclose(fid); type(fullfile(FIG, ['sameobj_att_heldout' LOGP '.txt']));
save(fullfile(FIG, ['sameobj_att_heldout' LOGP '.mat']), 'HO', 'NSPLIT');

function e = site_means(D, h)
% channel mean over its observations (picture T - D of the trials in h), noisy sites removed
s1 = zeros(1024, 1); n1 = s1;
for k = 1:numel(D)
    Dk = D{k}; ts = Dk.ts(:); u = h{k}; cnt = accumarray(ts(u), 1, [Dk.nS 1]); ob = Dk.obs;
    L = double(Dk.Wl) * sparse(ts(u), find(u), 1 ./ cnt(ts(u)), Dk.nS, numel(ts))';
    r = find(cnt(ob.g2) > 0 & cnt(ob.g1) > 0 & ~Dk.site.noisy(ob.site)); rw = Dk.site.row(ob.site(r)); ch = Dk.site.ch(ob.site(r));
    m = ob.sg(r) .* (L(sub2ind(size(L), rw, ob.g2(r))) - L(sub2ind(size(L), rw, ob.g1(r))));
    s1 = s1 + accumarray(ch, m, [1024 1]); n1 = n1 + accumarray(ch, 1, [1024 1]);
end
e = s1 ./ n1;
end
