%% gA_attention.m
% Group A pooled V1 attention analysis (comp4, comp_nat, comp_text,
% comp_back100, comp_half intact), in the object (template) frame.
%
% Unit of observation: one V1 site x one stimulus layout. Every layout was
% shown twice, once with each object attended (fg 2: P attended and on top;
% fg 1: S attended and on top). For a site whose true RF centre lies on one
% object only (not where the objects overlap, because occlusion flips with
% fg), modulation = response(that object attended) - response(other object
% attended), same layout, same site. The location is the RF centre in that
% object's template coordinates.
%   Sites are placed in the TRUE RF frame (dataset_pooling/rf_frame_check.m;
%   TRUEK / TRUESY as in cov_plot.m).
%   Responses: resp_<M>_<DS>.mat (pool_resp_cache.m), correct trials,
%   no baseline subtraction (conditions are interleaved).
%   Distance along the object: geodesic distance inside the object outline
%   from the shared start cue s (P: its cue cc; S: its cue 1), in template
%   units and as a fraction of the object's longest geodesic distance.
%
% Outputs (results/dataset_pooling/gA/):
%   gA_maps_<M>.png        late-window maps per dataset + pooled, crocodile and monkey
%   gA_maps_time_<M>.png   pooled maps over time windows
%   gA_summary_<M>.png     on-object modulation per dataset, time courses,
%                          modulation vs distance from the start cue
%   gA_<M>.mat             observations and summaries
%
% Inputs (workspace, optional): MONKEYS, SNR_TH, KERNEL, MIN_W, NBOOT, RF_EXCL,
%   AREA ('V1' default | 'V4': sites from the V4 RF files via pool_rf_sites.m,
%   responses from resp_<M>_<DS>_hi.mat; same true-frame transform as V1
%   unless V4K / V4SY (struct with fields N, F) are given)

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('SNR_TH', 'var'), SNR_TH = 2; end
if ~exist('KERNEL', 'var'), KERNEL = 15; end      % template units (RF radius ~ 27-32)
if ~exist('MIN_W', 'var'), MIN_W = 8; end         % kernel weight below which the map fades
if ~exist('NBOOT', 'var'), NBOOT = 1000; end
if ~exist('RF_EXCL', 'var'), RF_EXCL = 'disc'; end
if ~exist('AREA', 'var'), AREA = 'V1'; end
V4ARR = struct('N', 9:12, 'F', 14:16);
if strcmp(AREA, 'V1'), ATAG = ''; else, ATAG = ['_' AREA]; end
% RF_EXCL 'disc': the RF disc must not reach the other object; 'centre': only the centre is checked
[gx_, gy_] = meshgrid(linspace(-1, 1, 7)); DISC = gx_(gx_ .^ 2 + gy_ .^ 2 <= 1) + 1i * gy_(gx_ .^ 2 + gy_ .^ 2 <= 1);
if ~exist('GROUP', 'var'), GROUP = 'A'; end        % 'A' | 'B' | 'H' | 'C' | 'I'
OUT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling';
PFX = ['g' GROUP];
FIG = fullfile(OUT, PFX); if ~isfolder(FIG), mkdir(FIG); end
CODE = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes','_code'}, filesep) filesep];
cm = load([CODE 'cmap_3d.mat']);
COLS = [0.35 0.35 0.35; 0.18 0.55 0.34; 0.80 0.52 0.12; 0.20 0.45 0.75; 0.62 0.30 0.55];
CLIM = 0.12; PIX = 2;
% true RF frame (rf_frame_check.m; cov_plot.m): screen = k * (x + i * sy * y) of the RF-file coordinates
if GROUP == 'A'
    SETS = {'comp4', 'comp_nat', 'comp_text', 'comp_back100', 'comp_half'};
    LBL = {'comp4 (silhouette)', 'comp\_nat', 'comp\_text', 'comp\_back100 (scene)', 'comp\_half'};
    TRUEK.N = containers.Map(SETS, {0.75, 0.75, 0.75, 0.75, 0.75 * 28.93 / 25.86});
    TRUEK.F = containers.Map(SETS, {0.85, 0.85, 0.85, 0.85, 0.85});
    PPD = containers.Map(SETS, {25.86, 25.86, 25.86, 25.86, 28.93});         % N px/deg per set
elseif GROUP == 'H'      % same sessions: intact animals vs chimeras (chim_spread.m)
    SETS = {'comp_half', 'back_grid_half_NEW1', 'comp_half_chim', 'back_grid_half_NEW1_chim'};
    LBL = {'comp\_half intact', 'grid\_half intact', 'comp\_half chimera', 'grid\_half chimera'};
    kH = 0.85 * 25.62 / 22.85;
    TRUEK.N = containers.Map(SETS, {0.75 * 28.93 / 25.86, kH, 0.75 * 28.93 / 25.86, kH});
    TRUEK.F = containers.Map(SETS, {0.85, kH, 0.85, kH});
    PPD = containers.Map(SETS, {28.93, 25.62, 28.93, 25.62});
elseif GROUP == 'C'      % morph series, complexity 2-4, own templates per level (morph_spread.m)
    SETS = {'comp2', 'comp3', 'comp4'};
    LBL = {'comp2 (morph 2)', 'comp3 (morph 3)', 'comp4 (silhouette)'};
    TRUEK.N = containers.Map(SETS, {0.75, 0.75, 0.75});
    TRUEK.F = containers.Map(SETS, {0.85, 0.85, 0.85});
    PPD = containers.Map(SETS, {25.86, 25.86, 25.86});      % N 2022; F sets are 2024 (22.85, set in morph_spread)
elseif GROUP == 'I'      % natural pictures (grey / scene), observations only (spread_compare.m)
    SETS = {'comp_nat', 'comp_back100', 'comp_half'};
    LBL = {'comp\_nat (grey)', 'comp\_back100 (scene)', 'comp\_half (scene)'};
    TRUEK.N = containers.Map(SETS, {0.75, 0.75, 0.75 * 28.93 / 25.86});
    TRUEK.F = containers.Map(SETS, {0.85, 0.85, 0.85});
    PPD = containers.Map(SETS, {25.86, 25.86, 28.93});
else
    SETS = {'nat_9pos4', 'nat_grid4', 'back_grid4', 'back_grid_half_NEW1'};
    LBL = {'nat\_9pos4', 'nat\_grid4 (GC grid)', 'back\_grid4 (GC grid, city)', 'grid\_half (screen grid, city)'};
    TRUEK.N = containers.Map(SETS, {0.85, 0.85, 0.85, 0.85 * 25.62 / 22.85});
    TRUEK.F = containers.Map(SETS, {0.85, 0.85, 0.85, 0.85 * 25.62 / 22.85});
    PPD = containers.Map(SETS, {22.85, 22.85, 22.85, 25.62});
end
TRUESY = struct('N', 1, 'F', -1);
WINS = [0 100; 100 200; 200 300; 300 400; 400 500];
CLS = {'crocodile', 'monkey'};

for M = MONKEYS
    O = struct('ds', [], 'ch', [], 'pair', [], 'cls', [], 'w', [], 'role', [], 'm', [], 'd', [], 'dn', [], ...
        'edge', [], 'mEarly', [], 'g2', [], 'g1', [], 'sg', [], 'fOwn', [], 'row', [], 'sc', [], 'cue', []);
    GEOS = cell(1, numel(SETS));
    TC = [];                                      % obs x bins (time course of the modulation)
    nPairs = zeros(1, numel(SETS)); nCentre = zeros(1, numel(SETS));
    BT = cell(1, numel(SETS));                    % per-trial data for the bootstrap
    for k = 1:numel(SETS)
        ds = SETS{k};
        fC = fullfile(OUT, sprintf('cov_%s_%s.mat', M, ds)); fR = fullfile(OUT, sprintf('resp_%s_%s%s.mat', M, ds, repmat('_hi', 1, ~strcmp(AREA, 'V1'))));
        if ~isfile(fR), fprintf('%s %s: no response cache, skipped\n', M, ds); continue; end
        C = load(fC, 'site', 'info'); R = load(fR);
        TPL = C.info.TPL;
        if any(GROUP == 'HC') || k == 1 || ~exist('GEO', 'var') || numel(GEO) < 2, GEO = geodesic_maps(TPL, PIX); end   % chimeras: own templates
        GEOS{k} = GEO;
        tbin = double(R.tbin);
        % sites in the true frame
        kT = TRUEK.(M)(ds); sy = TRUESY.(M);
        if strcmp(AREA, 'V1')
            site = C.site; raw = site.c / C.info.k; rraw = site.r / C.info.k;
        else
            if M == 'N', per = '2022'; else, per = 'F'; end
            site = pool_rf_sites(M, per, V4ARR.(M)); raw = site.c; rraw = site.r;
            if M == 'N', kT = 0.75 * PPD(ds) / 25.86; end   % V4 maps exist only from 2022 (true scale 0.75 at 25.86 px/deg)
            if exist('V4K', 'var'), kT = kT * V4K.(M); end
            if exist('V4SY', 'var'), sy = V4SY.(M); end
        end
        site.c = kT * (real(raw) + 1i * sy * imag(raw)); site.r = kT * rraw;
        if ~isfield(R, 'chans'), R.chans = 1:512; end
        [okc, site.row] = ismember(site.ch, R.chans);
        site = site(okc, :);
        site = site(R.SNR_day(site.row) >= SNR_TH & isfinite(site.c), :);
        % per-geometry late / early means from trial windows
        nS = height(R.stim);
        Avg = spdiags(1 ./ R.stim.nTr, 0, nS, nS) * sparse(R.trialStim, 1:numel(R.trialStim), 1, nS, numel(R.trialStim));
        late = double(R.Wlate) * Avg'; early = double(R.Wearly) * Avg';      % 512 x nS
        % pair fg 2 with fg 1 of the same layout
        st = R.stim;
        key = [st.arr, round([real(st.aP) imag(st.aP) real(st.bP) imag(st.bP) real(st.aS) imag(st.aS) real(st.bS) imag(st.bS)] * 1e3), st.refl];
        i2 = find(st.fg == 2); [f, loc] = ismember(key(i2, :), key(st.fg == 1, :), 'rows');
        i1all = find(st.fg == 1);
        pairs = [i2(f), i1all(loc(f))];               % [P attended, S attended]
        nPairs(k) = size(pairs, 1);
        c = site.c.';
        for j = 1:size(pairs, 1)
            g2 = pairs(j, 1); g1 = pairs(j, 2);
            cP = st.cls(g2); cS = 3 - cP;
            wP = (c - st.bP(g2)) / st.aP(g2);
            wS = (c - st.bS(g2)) / st.aS(g2); if st.refl(g2), wS = conj(wS); end
            onP = inpolygon(real(wP), imag(wP), real(TPL(cP).w), imag(TPL(cP).w));
            onS = inpolygon(real(wS), imag(wS), real(TPL(cS).w), imag(TPL(cS).w));
            % does the RF disc (true radius) reach into P or S? (screen coordinates)
            pPscr = st.aP(g2) * TPL(cP).w + st.bP(g2);
            if st.refl(g2), pSscr = st.aS(g2) * conj(TPL(cS).w) + st.bS(g2); else, pSscr = st.aS(g2) * TPL(cS).w + st.bS(g2); end
            Dp = site.c + site.r .* DISC.';                               % nSite x nPts
            inDP = reshape(inpolygon(real(Dp(:)), imag(Dp(:)), real(pPscr), imag(pPscr)), size(Dp));
            inDS = reshape(inpolygon(real(Dp(:)), imag(Dp(:)), real(pSscr), imag(pSscr)), size(Dp));
            touchS = any(inDS, 2).'; touchP = any(inDP, 2).';
            fracP = mean(inDP & ~inDS, 2).'; fracS = mean(inDS & ~inDP, 2).';
            dLate = late(site.row, g2) - late(site.row, g1);          % P attended - S attended
            dEarly = early(site.row, g2) - early(site.row, g1);
            dT = squeeze(double(R.stimMean(site.row, g2, :) - R.stimMean(site.row, g1, :)));
            if size(dT, 2) == 1, dT = dT'; end
            for role = 1:2                                        % 1 = RF on P, 2 = RF on S
                if role == 1, sel = onP & ~onS; w = wP; cl = cP; sg = 1; cue = st.cc(g2); tOth = touchS; fOwn = fracP;
                else,         sel = onS & ~onP; w = wS; cl = cS; sg = -1; cue = 1; tOth = touchP; fOwn = fracS; end
                nCentre(k) = nCentre(k) + sum(sel);
                if strcmp(RF_EXCL, 'disc'), sel = sel & ~tOth; end   % RF must not reach the other object
                sel = find(sel);
                if isempty(sel), continue; end
                [dg, dgn, ed] = geo_lookup(GEO(cl), cue, w(sel));
                n = numel(sel);
                O.g2 = [O.g2; g2 * ones(n, 1)]; O.g1 = [O.g1; g1 * ones(n, 1)]; O.sg = [O.sg; sg * ones(n, 1)];
                O.fOwn = [O.fOwn; fOwn(sel).'];
                O.ds = [O.ds; k * ones(n, 1)]; O.ch = [O.ch; site.ch(sel)]; O.row = [O.row; site.row(sel)]; O.pair = [O.pair; j * ones(n, 1)];
                O.cls = [O.cls; cl * ones(n, 1)]; O.w = [O.w; w(sel).']; O.role = [O.role; role * ones(n, 1)];
                O.m = [O.m; sg * dLate(sel)]; O.mEarly = [O.mEarly; sg * dEarly(sel)];
                O.d = [O.d; dg]; O.dn = [O.dn; dgn]; O.edge = [O.edge; ed];
                if role == 1, scl = abs(st.aP(g2)); else, scl = abs(st.aS(g2)); end   % template units -> screen px
                O.sc = [O.sc; scl * ones(n, 1)]; O.cue = [O.cue; cue * ones(n, 1)];
                TC = [TC; sg * dT(sel, :)]; %#ok<AGROW>
            end
        end
        BT{k} = struct('W', double(R.Wlate), 'We', double(R.Wearly), 'trialStim', R.trialStim, 'nS', nS, 'nRow', numel(R.chans));
        fprintf('%s %-13s %4d sites, %3d layouts, %6d observations with RF centre on one object, %6d kept (%s)\n', ...
            M, ds, height(site), nPairs(k), nCentre(k), sum(O.ds == k), RF_EXCL);
    end
    if isempty(O.m), continue; end
    if any(GROUP == 'HCI')                        % observations only; statistics and figures in chim_spread.m / morph_spread.m
        ppd = cellfun(@(d) PPD(d), SETS);
        save(fullfile(FIG, sprintf('%s%s_%s.mat', PFX, ATAG, M)), 'O', 'TC', 'tbin', 'SETS', 'LBL', 'GEOS', 'ppd', ...
            'nPairs', 'nCentre', 'SNR_TH', 'RF_EXCL', 'AREA', '-v7.3');
        fprintf('saved %s%s_%s.mat\n', PFX, ATAG, M);
        continue
    end
    dsHave = unique(O.ds)';

    %% summaries: site = channel (matched across datasets), mean over sites
    % 95% CI from a hierarchical bootstrap: trials are resampled within every
    % stimulus layout and condition (the same trials for all channels, which
    % were recorded together), and channels are resampled (the same draw for
    % every dataset, so dataset contrasts are paired by site).
    [uch, ~, ci_] = unique(O.ch); nCh = numel(uch); nObs = numel(O.m);
    eb = 0:0.2:1; [~, dbin] = histc(min(O.dn, 0.9999), eb); %#ok<HISTC>
    grp = {};                                     % rows of the statistic vector
    for k = dsHave, grp{end + 1} = O.ds == k; end %#ok<AGROW>
    grp{end + 1} = true(nObs, 1);
    for q = 1:5, grp{end + 1} = dbin == q; end  %#ok<AGROW>     pooled, per distance bin
    for k = dsHave, for q = 1:5, grp{end + 1} = O.ds == k & dbin == q; end, end %#ok<AGROW>
    nG = numel(grp);
    Gm = cell(1, nG);
    for q = 1:nG
        r = find(grp{q});
        Gm{q} = sparse(ci_(r), r, 1, nCh, nObs);
    end
    statFun = @(m, cw) cellfun(@(G) wmean(G, m, cw), Gm);
    linObs = cell(1, numel(SETS));
    for k = dsHave
        r = find(O.ds == k);
        linObs{k} = struct('r', r, 'l2', sub2ind([BT{k}.nRow BT{k}.nS], O.row(r), O.g2(r)), ...
            'l1', sub2ind([BT{k}.nRow BT{k}.nS], O.row(r), O.g1(r)), 'sg', O.sg(r));
    end
    est = statFun(O.m, ones(nCh, 1)); estE = statFun(O.mEarly, ones(nCh, 1));
    boot = zeros(NBOOT, nG); bootE = boot;
    rng(11);
    for b = 1:NBOOT
        mb_ = zeros(nObs, 1); me_ = mb_;
        for k = dsHave
            [L, E] = trial_resample(BT{k});
            q = linObs{k};
            mb_(q.r) = q.sg .* (L(q.l2) - L(q.l1)); me_(q.r) = q.sg .* (E(q.l2) - E(q.l1));
        end
        cw = accumarray(randi(nCh, nCh, 1), 1, [nCh 1]);
        boot(b, :) = statFun(mb_, cw); bootE(b, :) = statFun(me_, cw);
    end
    CI = prctile(boot, [2.5 97.5])'; CIE = prctile(bootE, [2.5 97.5])';
    nK = numel(dsHave);
    S = struct();
    for q = 1:nK + 1
        if q <= nK, k = dsHave(q); r = O.ds == k; else, k = 0; r = true(nObs, 1); end
        [u2, ~, si] = unique(O.ch(r));
        tcs = zeros(numel(u2), numel(tbin)); Tk = TC(r, :);
        for bb = 1:numel(tbin), tcs(:, bb) = accumarray(si, Tk(:, bb), [], @mean); end
        S(k + 1).mean = est(q); S(k + 1).ci = CI(q, :); S(k + 1).early = estE(q); S(k + 1).earlyCI = CIE(q, :);
        S(k + 1).nSite = numel(u2); S(k + 1).nObs = sum(r);
        S(k + 1).tc = mean(tcs, 1); S(k + 1).tcse = std(tcs, 0, 1) / sqrt(numel(u2));
        if k == 0, ix = nK + 1 + (1:5); else, ix = nK + 6 + (q - 1) * 5 + (1:5); end
        S(k + 1).dist = est(ix); S(k + 1).distCI = CI(ix, :)';
    end
    % contrasts (bootstrap distribution of differences)
    i4 = find(dsHave == 1 & GROUP == 'A');
    CON = struct('name', {}, 'est', {}, 'ci', {}, 'p', {});
    if ~isempty(i4) && nK > 1
        oth = setdiff(1:nK, i4);
        d = boot(:, i4) - mean(boot(:, oth), 2); d0 = est(i4) - mean(est(oth));
        CON(end + 1) = struct('name', 'comp4 - mean of the other sets', 'est', d0, 'ci', prctile(d, [2.5 97.5]), 'p', pboot(d));
        for a_ = 2:nK
            for b_ = a_ + 1:nK
                if GROUP == 'A' && (dsHave(a_) == 1 || dsHave(b_) == 1), continue; end
                d = boot(:, a_) - boot(:, b_);
                CON(end + 1) = struct('name', sprintf('%s - %s', SETS{dsHave(a_)}, SETS{dsHave(b_)}), ...
                    'est', est(a_) - est(b_), 'ci', prctile(d, [2.5 97.5]), 'p', pboot(d)); %#ok<SAGROW>
            end
        end
    end
    ix = nK + 1 + (1:5);
    d = mean(boot(:, ix(4:5)), 2) - mean(boot(:, ix(1:2)), 2);
    CON(end + 1) = struct('name', 'far (0.6-1) - near (0-0.4) the start cue, pooled', ...
        'est', mean(est(ix(4:5))) - mean(est(ix(1:2))), 'ci', prctile(d, [2.5 97.5]), 'p', pboot(d));
    fprintf('\nmonkey %s %s (RF_EXCL = %s), attended - distractor, site means [95%% CI, trials + sites resampled]:\n', M, AREA, RF_EXCL);
    fprintf('  %-13s  200-500 ms                    40-100 ms (should be ~0)     sites    obs\n', '');
    for q = 1:nK + 1
        if q <= nK, k = dsHave(q); nm = SETS{k}; else, k = 0; nm = ['pooled ' GROUP]; end
        fprintf('  %-13s  %+.3f [%+.3f %+.3f]     %+.3f [%+.3f %+.3f]     %3d  %6d\n', nm, S(k + 1).mean, S(k + 1).ci, ...
            S(k + 1).early, S(k + 1).earlyCI, S(k + 1).nSite, S(k + 1).nObs);
    end
    fprintf('  vs distance from the start cue (fifths of the longest path), pooled: %s\n', mat2str(round(S(1).dist, 3)));
    for q = 1:numel(CON), fprintf('  %-48s %+.3f [%+.3f %+.3f]  P = %.2g\n', CON(q).name, CON(q).est, CON(q).ci, CON(q).p); end

    %% maps (late window) per dataset and pooled
    rowsK = [dsHave 0];
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 18 3.1 * numel(rowsK) + 1.5], 'Visible', 'off');
    tl = tiledlayout(fig, numel(rowsK), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for ri = 1:numel(rowsK)
        k = rowsK(ri);
        for cl = 1:2
            ax = nexttile(tl);
            r = (O.ds == k | k == 0) & O.cls == cl;
            draw_map(ax, GEO(cl), O.w(r), O.m(r), KERNEL, MIN_W, cm.cmap_3d, CLIM);
            if k == 0, nm = ['pooled ' GROUP]; else, nm = LBL{k}; end
            title(ax, sprintf('%s, %s: %d obs', nm, CLS{cl}, sum(r)), 'FontWeight', 'normal', 'FontSize', 7, 'Visible', 'on');
        end
    end
    cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = 'attended - distractor (200-500 ms)';
    title(tl, sprintf('Monkey %s, %s, group %s: modulation at the RF location on each object (true RF frame, RF exclusion: %s)', M, AREA, GROUP, RF_EXCL), 'FontSize', 8);
    exportgraphics(fig, fullfile(FIG, sprintf('%s_maps%s_%s.png', PFX, ATAG, M)), 'Resolution', 200); close(fig);

    %% pooled maps over time windows
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 24 5.2], 'Visible', 'off');
    tl = tiledlayout(fig, 2, size(WINS, 1), 'TileSpacing', 'compact', 'Padding', 'compact');
    for cl = 1:2
        for wi = 1:size(WINS, 1)
            ax = nexttile(tl);
            inb = tbin >= WINS(wi, 1) & tbin < WINS(wi, 2);
            r = O.cls == cl;
            draw_map(ax, GEO(cl), O.w(r), mean(TC(r, inb), 2), KERNEL, MIN_W, cm.cmap_3d, CLIM);
            title(ax, sprintf('%s, %d-%d ms', CLS{cl}, WINS(wi, :)), 'FontWeight', 'normal', 'FontSize', 7, 'Visible', 'on');
        end
    end
    cb = colorbar(ax); cb.Layout.Tile = 'east';
    title(tl, sprintf('Monkey %s, %s, pooled group %s over time', M, AREA, GROUP), 'FontSize', 8);
    exportgraphics(fig, fullfile(FIG, sprintf('%s_maps_time%s_%s.png', PFX, ATAG, M)), 'Resolution', 200); close(fig);

    %% summary figure
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 18 6], 'Visible', 'off', ...
        'DefaultAxesFontName', 'Arial', 'DefaultAxesFontSize', 7, 'DefaultAxesTickDir', 'out', 'DefaultAxesBox', 'off');
    ax = subplot(1, 3, 1); hold(ax, 'on');
    for q = 1:numel(rowsK)
        k = rowsK(q); if k == 0, col = [0 0 0]; else, col = COLS(k, :); end
        errorbar(ax, q, S(k + 1).mean, S(k + 1).mean - S(k + 1).ci(1), S(k + 1).ci(2) - S(k + 1).mean, 'o', ...
            'Color', col, 'MarkerFaceColor', col, 'MarkerSize', 4, 'LineWidth', 1);
    end
    yline(ax, 0, 'Color', [.78 .78 .78]);
    lab = [LBL(dsHave) {'pooled'}];
    set(ax, 'XTick', 1:numel(rowsK), 'XTickLabel', lab, 'XLim', [0.5 numel(rowsK) + 0.5]); xtickangle(ax, 40);
    ylabel(ax, 'Modulation 200-500 ms (site mean, 95% CI)');
    ax = subplot(1, 3, 2); hold(ax, 'on');
    for k = dsHave, plot(ax, tbin, S(k + 1).tc, 'Color', COLS(k, :), 'LineWidth', 0.8); end
    fill(ax, [tbin fliplr(tbin)], [S(1).tc + S(1).tcse fliplr(S(1).tc - S(1).tcse)], 'k', 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    plot(ax, tbin, S(1).tc, 'k', 'LineWidth', 1.5);
    yline(ax, 0, 'Color', [.78 .78 .78]); xline(ax, 0, ':');
    xlabel(ax, 'Time (ms)'); ylabel(ax, 'Attended - distractor'); set(ax, 'XLim', [-100 500]);
    ax = subplot(1, 3, 3); hold(ax, 'on');
    xc = 0.1:0.2:0.9;
    for k = dsHave, plot(ax, xc, S(k + 1).dist, '-', 'Color', [COLS(k, :) 0.6], 'LineWidth', 0.8); end
    errorbar(ax, xc, S(1).dist, S(1).dist - S(1).distCI(1, :), S(1).distCI(2, :) - S(1).dist, 'ko-', ...
        'MarkerFaceColor', 'k', 'MarkerSize', 3.5, 'LineWidth', 1.2);
    yline(ax, 0, 'Color', [.78 .78 .78]);
    xlabel(ax, 'Distance from start cue (fraction of longest path)'); ylabel(ax, 'Modulation 200-500 ms');
    sgtitle(fig, sprintf('Monkey %s, %s, group %s, RF on one object only (exclusion: %s); 95%% CI: trials + sites resampled', M, AREA, GROUP, RF_EXCL), 'FontSize', 8);
    exportgraphics(fig, fullfile(FIG, sprintf('%s_summary%s_%s.png', PFX, ATAG, M)), 'Resolution', 250); close(fig);

    save(fullfile(FIG, sprintf('%s%s_%s.mat', PFX, ATAG, M)), 'O', 'TC', 'S', 'CON', 'est', 'CI', 'estE', 'CIE', 'tbin', 'SETS', ...
        'nPairs', 'nCentre', 'SNR_TH', 'KERNEL', 'RF_EXCL', 'NBOOT', 'AREA', '-v7.3');
end

%% helpers
function s = wmean(G, m, cw)
% mean over channels of each channel's mean observation, channel weights cw
cnt = full(sum(G, 2)); has = cnt > 0;
sm = full(G * m) ./ max(cnt, 1);
s = sum(cw(has) .* sm(has)) / sum(cw(has));
end

function [L, E] = trial_resample(B)
% resample trials within each stimulus layout x condition; same trials for all channels
ids = B.trialStim(:); nt = numel(ids);
cnt = accumarray(ids, 1, [B.nS 1]);
[sid, ord] = sort(ids);
starts = zeros(B.nS, 1); starts(sid(end:-1:1)) = nt:-1:1;     % first position of each id in the sorted list
draw = ord(starts(sid) - 1 + ceil(rand(nt, 1) .* cnt(sid)));
Gs = sparse(sid, 1:nt, 1 ./ cnt(sid), B.nS, nt);
L = B.W(:, draw) * Gs.'; E = B.We(:, draw) * Gs.';
end

function p = pboot(d)
% two-sided bootstrap P (normal approximation from the bootstrap SE)
p = 2 * normcdf(-abs(mean(d)) / std(d));
end

function GEO = geodesic_maps(TPL, PIX)
% raster of each template object and geodesic distance from each cue
for c = 1:2
    w = TPL(c).w;
    xv = floor(min(real(w))) - 10:PIX:ceil(max(real(w))) + 10;
    yv = floor(min(imag(w))) - 10:PIX:ceil(max(imag(w))) + 10;
    [XX, YY] = meshgrid(xv, yv);
    mask = inpolygon(XX, YY, real(w), imag(w));
    D = cell(1, 2);
    for q = 1:2
        cu = TPL(c).cue(q);
        [~, i0] = min(abs((XX(mask) + 1i * YY(mask)) - cu));
        idx = find(mask); seed = false(size(mask)); seed(idx(i0)) = true;
        D{q} = bwdistgeodesic(mask, seed, 'quasi-euclidean') * PIX;
    end
    edge = bwdist(~mask) * PIX;                    % distance to the outline (inside)
    GEO(c) = struct('xv', xv, 'yv', yv, 'mask', mask, 'D', {D}, 'edge', edge, 'w', w, ...
        'cue', TPL(c).cue, 'Dmax', [max(D{1}(mask)) max(D{2}(mask))]); %#ok<AGROW>
end
end

function [d, dn, ed] = geo_lookup(G, cue, w)
ci = round((real(w(:)) - G.xv(1)) / (G.xv(2) - G.xv(1))) + 1;
ri = round((imag(w(:)) - G.yv(1)) / (G.yv(2) - G.yv(1))) + 1;
ci = min(max(ci, 1), numel(G.xv)); ri = min(max(ri, 1), numel(G.yv));
li = sub2ind(size(G.mask), ri, ci);
d = G.D{cue}(li); dn = d / G.Dmax(cue); ed = G.edge(li);
end

function draw_map(ax, G, w, v, sd, minW, cmap, clim_)
[XX, YY] = meshgrid(G.xv, G.yv);
pix = G.xv(2) - G.xv(1);
ci = round((real(w) - G.xv(1)) / pix) + 1; ri = round((imag(w) - G.yv(1)) / pix) + 1;
ok = ci >= 1 & ci <= numel(G.xv) & ri >= 1 & ri <= numel(G.yv) & isfinite(v);
A = accumarray([ri(ok) ci(ok)], v(ok), size(XX)); Nn = accumarray([ri(ok) ci(ok)], 1, size(XX));
h = ceil(3 * sd / pix); k = exp(-0.5 * ((-h:h) * pix / sd) .^ 2);
bl = @(X) conv2(conv2(X, k, 'same'), k', 'same');
Wt = bl(Nn); Mp = bl(A) ./ max(Wt, eps);
alpha = min(1, Wt / minW) .* G.mask;
image(ax, G.xv, G.yv, ind2rgb(round(rescale(Mp, 1, size(cmap, 1), 'InputMin', -clim_, 'InputMax', clim_)), cmap), ...
    'AlphaData', alpha);
hold(ax, 'on');
plot(ax, real(G.w([1:end 1])), imag(G.w([1:end 1])), 'Color', [.25 .25 .25], 'LineWidth', 0.5);
plot(ax, real(G.cue), imag(G.cue), 'o', 'MarkerSize', 3, 'MarkerFaceColor', [0.95 0.75 0.1], 'MarkerEdgeColor', 'none');
set(ax, 'YDir', 'normal', 'DataAspectRatio', [1 1 1], 'Visible', 'off', 'Color', 'none');
colormap(ax, cmap); clim(ax, [-clim_ clim_]);
end
