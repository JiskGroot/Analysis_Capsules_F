%% cov_build.m
% Coverage cache for pooling the Shapes datasets (groups A + B, see
% results/dataset_inventory): maps every V1 site's RF centre on every
% correct, intact-object trial into the template frame of both objects
% (crocodile = class 1, monkey = class 2, complexity 4).
%
% Geometry per stimulus (generators _code/make*_shapes_*.m):
%   P = the object the targeted RF was placed on (ALLMAT col 5 = class, col 7 = cc).
%       Similarity transform, no reflection: template cue cc -> s, cue 3-cc -> tP.
%       tP = t_fig if fg == 2 (P on top / attended), else t_back.
%   S = the other object: template cues 1,2 -> (s, t2) with or without reflection.
%       Generator rule: no reflection unless S then covers the targeted RF circle.
%       (nat_9pos4: reflection taken from the image fit in fig4_proj_geom_<M>.mat.)
%   Screen = a * w + b (or a * conj(w) + b when reflected), w = template coords,
%   screen coords centred, y up.
% Targeted RF ("designed RF") = P(anchor), anchor = template RF point (comp sets),
%   growth-cone centre `pos` (2024 grids), grid point `pos` (2025 grid), or the
%   9pos position-3 anchor. Its spread within an array checks the geometry; its
%   ratio to the RF-file median gives the scale k each dataset used, which is then
%   applied to every site's RF so the sites sit in the same frame as the design.
%
% Output: <OUT_DIR>/cov_<M>_<dataset>.mat with
%   T  table, one row per kept trial: z day fg cls cc cones pos aP bP aS bS refl trial
%      (trial = row in ALLMAT = trial index in normMUA)
%   site table: ch array c (complex screen px) r (px) snr
%   info struct: k, anchor spread, match counts, reflection check
%
% Inputs (workspace, optional): MONKEYS, DATASETS (cellstr), OUT_DIR,
%   HALF (0 default = intact trials; 1 = chimera trials of comp_half and
%   back_grid_half_NEW1, templates from _logs/temp_figs_half.mat complexity 1
%   (crocodile front + monkey hind legs; monkey front + crocodile tail), output
%   cov_<M>_<dataset>_chim.mat)

if ~exist('MONKEYS', 'var'), MONKEYS = 'NF'; end
if ~exist('HALF', 'var'), HALF = 0; end
if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\dataset_pooling'; end
if ~isfolder(OUT_DIR), mkdir(OUT_DIR); end
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
GEOM9 = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4';
HX = 512; HY = 384;

% dataset spec: name, data file stem, rule, RF period, columns (correct, day, half)
SPEC.N = {
  'comp2',               'Shapes_comp2',              'comp',  '2022', [9 10 0]
  'comp3',               'Shapes_comp3',              'comp',  '2022', [9 10 0]
  'comp4',               'Shapes_comp4',              'comp',  '2022', [9 10 0]
  'comp_nat',            'Shapes_comp_nat',           'comp',  '2022', [9 10 0]
  'comp_text',           'Shapes_comp_text',          'comp',  '2022', [9 10 0]
  'comp_back100',        'Shapes_comp_back100',       'comp',  '2022', [9 10 0]
  'comp_half',           'Shapes_comp_half',          'comp',  '2022', [10 11 9]
  'nat_9pos4',           'Shapes_nat_9pos4',          '9pos',  '2024', [9 10 0]
  'nat_grid4',           'comp2',                     'gcgrid','2024', [9 10 0]
  'back_grid4',          'back_grid4',                'gcgrid','2024', [9 10 0]
  'back_grid_half_NEW1', 'back_grid_half_NEW1',       'sgrid', '2024', [10 11 9]};
SPEC.F = {
  'comp2',               'comp2',                     'comp',  'F', [9 10 0]
  'comp3',               'comp3',                     'comp',  'F', [9 10 0]
  'comp4',               'comp4',                     'comp',  'F', [9 10 0]
  'comp_nat',            'comp_nat',                  'comp',  'F', [9 10 0]
  'comp_text',           'comp_text',                 'comp',  'F', [9 10 0]
  'comp_back100',        'comp_back100',              'comp',  'F', [9 10 0]
  'comp_half',           'comp_half',                 'comp',  'F', [10 11 9]
  'nat_9pos4',           'nat_9pos4',                 '9pos',  'F', [9 10 0]
  'back_grid4',          'back_grid4',                'gcgrid','F', [9 10 0]
  'back_grid_half_NEW1', 'back_grid_half_NEW1',       'sgrid', 'F', [10 11 9]};

% 2025 screen grid points in template coordinates (make_randatab_shapes_back_grid_half_NEW.m)
nr = 11; [xg, yg] = meshgrid(1:nr, 1:nr);
xg = (xg(:) - nr / 3.5) * 70; yg = (yg(:) + nr / 9) * 25;
xg(1:2:end) = []; yg(1:2:end) = [];
SGRID = xg + 1i * yg;
GC = [2 4 6];
th = linspace(0, 2 * pi, 65); th(end) = [];

for M = MONKEYS
    L = [B 'monkey' M filesep '_logs' filesep];
    if HALF, tf = load([L 'temp_figs_half.mat']); else, tf = load([L 'temp_figs.mat']); end
    tf = tf.temp_figures;
    S = SPEC.(M);
    for k = 1:size(S, 1)
        ds = S{k, 1};
        if exist('DATASETS', 'var') && ~ismember(ds, DATASETS), continue; end
        rule = S{k, 3}; per = S{k, 4}; cols = S{k, 5};
        % template complexity: chimeras 1; morph sets comp1-comp3 their own level; all others 4
        tokc = regexp(ds, '^comp([123])$', 'tokens', 'once');
        if HALF, cpx = 1; elseif ~isempty(tokc), cpx = str2double(tokc{1}); else, cpx = 4; end
        clear TPL
        for c = 1:2
            t = tf.(sprintf('class%d_complexity%d', c, cpx));
            TPL(c).w = double(t.X(:)) + 1i * double(t.Y(:)); %#ok<SAGROW>
            TPL(c).cue = double(t.cues(:, 1)) + 1i * double(t.cues(:, 2));
            TPL(c).rf = double(t.RFs(:, 1)) + 1i * double(t.RFs(:, 2));
            TPL(c).gc = double(t.all_centers(:, 1)) + 1i * double(t.all_centers(:, 2));
            TPL(c).gcr = double(t.all_radii(:));
            TPL(c).ms = double(t.mean_size);
        end
        if HALF && cols(3) == 0, continue; end              % no chimeras in this set
        out = fullfile(OUT_DIR, sprintf('cov_%s_%s%s.mat', M, ds, repmat('_chim', 1, HALF > 0)));
        fprintf('\n=== %s %s (%s)\n', M, ds, rule);

        %% data trials
        mt = matfile([B 'monkey' M filesep 'ObjAtt_' S{k, 2} '_MUA_trials.mat']);
        AM = mt.ALLMAT;
        keep = AM(:, cols(1)) == 1;
        if cols(3) > 0, keep = keep & AM(:, cols(3)) == HALF; end
        trialAll = find(keep);                           % row in ALLMAT / trial in normMUA
        AM = AM(keep, :);
        day = AM(:, cols(2));
        if HALF, tl = 'chimera'; else, tl = 'intact'; end
        fprintf('  %d correct %s trials\n', size(AM, 1), tl);

        %% design rows from every session table
        d = dir([L 'RANDTAB_ObjAtt_Shapes_' ds '_monkey' M '_*.mat']);
        DK = []; DC = []; DH = [];
        for j = 1:numel(d)
            R = load(fullfile(d(j).folder, d(j).name));
            [~, iu] = unique(R.RANDTAB(:, 1)); RT = R.RANDTAB(iu, :);
            for i = 1:size(RT, 1)
                f = sprintf('stim_%d', RT(i, 1));
                if ~isfield(R.ALLCOORDS, f), continue; end
                v = R.ALLCOORDS.(f);
                if size(RT, 2) >= 9, h = RT(i, 9); else, h = NaN; end
                DK = [DK; RT(i, 2:5), round(RT(i, 6) * 100), RT(i, 7:8)]; %#ok<AGROW>
                vs = double(v.s); vf = double(v.t_fig); vb = double(v.t_back);
                DC = [DC; vs(1) + 1i * vs(2), vf(1) + 1i * vf(2), vb(1) + 1i * vb(2), double(RT(i, 1))]; %#ok<AGROW>
                DH = [DH; h]; %#ok<AGROW>
            end
        end
        DHk = DH; DHk(isnan(DHk)) = -1;
        [~, iu] = unique([round([real(DC(:, 1:3)) imag(DC(:, 1:3))] * 1e3) DK DHk], 'rows', 'stable');
        DK = DK(iu, :); DC = DC(iu, :); DH = DH(iu);
        fprintf('  %d session tables, %d distinct design stimuli\n', numel(d), size(DK, 1));

        %% match trials to design rows (attributes, angle to 0.01 deg; half must agree when logged)
        TK = [AM(:, 2:5), round(AM(:, 6) * 100), AM(:, 7:8)];
        [uk, ~, ik] = unique(TK, 'rows');
        nT = size(AM, 1); gi = zeros(nT, 1); amb = false(nT, 1);
        for u = 1:size(uk, 1)
            cand = find(all(DK == uk(u, :), 2) & (isnan(DH) | DH == HALF));
            if isempty(cand), continue; end
            cc_ = DC(cand, 1:3);
            if size(unique(round([real(cc_) imag(cc_)] * 1e3), 'rows'), 1) > 1
                amb(ik == u) = true; continue;
            end
            gi(ik == u) = cand(1);
        end
        ok = gi > 0;
        fprintf('  matched %d / %d trials (%.1f%%), ambiguous %d\n', sum(ok), nT, 100 * mean(ok), sum(amb));
        AM = AM(ok, :); day = day(ok); gi = gi(ok); nT = size(AM, 1); trial = trialAll(ok);

        %% geometry
        cls = AM(:, 5); fg = AM(:, 4); cc = AM(:, 7); cones = AM(:, 3); pos = AM(:, 8);
        s = DC(gi, 1); tfg = DC(gi, 2); tbk = DC(gi, 3); z = real(DC(gi, 4));
        tP = tbk; tP(fg == 2) = tfg(fg == 2);
        t2 = tfg; t2(fg == 2) = tbk(fg == 2);
        aP = zeros(nT, 1); bP = aP; aS = aP; bS = aP; refl = false(nT, 1); anc = nan(nT, 1);
        for i = 1:nT
            P = TPL(cls(i)); Q = TPL(3 - cls(i));
            c1 = P.cue(cc(i)); c2 = P.cue(3 - cc(i));
            aP(i) = (tP(i) - s(i)) / (c2 - c1); bP(i) = s(i) - aP(i) * c1;
            switch rule
                case 'comp'
                    rr = find(GC == cones(i)); if cc(i) == 2, rr = 4 - rr; end
                    anc(i) = aP(i) * P.rf(rr) + bP(i);
                case 'gcgrid'
                    if pos(i) <= numel(P.gc), anc(i) = aP(i) * P.gc(pos(i)) + bP(i); end
                case 'sgrid'
                    anc(i) = aP(i) * SGRID(pos(i)) + bP(i);
                case '9pos'
                    if pos(i) == 3, anc(i) = aP(i) * P.rf(end) + bP(i); end
            end
            % S without (r=1) and with (r=2) reflection
            for r = 1:2
                if r == 1, q1 = Q.cue(1); q2 = Q.cue(2); else, q1 = conj(Q.cue(1)); q2 = conj(Q.cue(2)); end
                a_ = (t2(i) - s(i)) / (q2 - q1); b_ = s(i) - a_ * q1;
                AS(r) = a_; BS(r) = b_; %#ok<SAGROW>
            end
            aS(i) = AS(1); bS(i) = BS(1);
            SA{i} = AS; SB{i} = BS; %#ok<SAGROW>
        end

        %% designed RF per targeted array, and the RF-file scale k
        arr = AM(:, 2);
        ua = unique(arr);
        info = struct('ds', ds, 'rule', rule, 'nMatched', nT, 'nAmb', sum(amb), 'nDesign', size(DK, 1));
        [rfc, rfr, rfch, rfarr, medArr] = cov_rf(M, per, B);
        Ra = nan(numel(ua), 1); spread = Ra; Fm = Ra;
        for j = 1:numel(ua)
            v = anc(arr == ua(j) & ~isnan(anc));
            if isempty(v), continue; end
            Ra(j) = median(real(v)) + 1i * median(imag(v));
            spread(j) = median(abs(v - Ra(j)));
            if isKey(medArr, ua(j)), Fm(j) = medArr(ua(j)); end
        end
        okk = ~isnan(Ra) & ~isnan(Fm);
        kfit = real(sum(Ra(okk) .* conj(Fm(okk))) / sum(abs(Fm(okk)) .^ 2));
        info.arrays = ua; info.designedRF = Ra; info.anchorSpread = spread; info.fileMedian = Fm; info.k = kfit;
        info.kResid = abs(Ra(okk) - kfit * Fm(okk));
        fprintf('  designed RF spread (median px): %s\n', mat2str(round(spread', 2)));
        fprintf('  scale k = %.3f; residual per array (px): %s\n', kfit, mat2str(round(info.kResid', 1)));

        %% reflection of S
        if strcmp(rule, '9pos')
            G = load(fullfile(GEOM9, sprintf('fig4_proj_geom_%s.mat', M)), 'G'); G = G.G;
            [f9, i9] = ismember(z, G.z);
            refl(f9) = G.refl(i9(f9));
            info.reflSource = sprintf('image fit (%d of %d stimuli found)', sum(f9), nT);
        else
            nAmbRefl = 0;
            for i = 1:nT
                ja = find(ua == arr(i));
                ctr = Ra(ja);
                if strcmp(rule, 'comp'), rad = abs(aP(i)) * TPL(cls(i)).ms;
                else, rad = kfit * median(rfr(rfarr == arr(i) | false)); if isnan(rad) || isempty(rad), rad = 20; end
                end
                circ = ctr + rad * exp(1i * th);
                Q = TPL(3 - cls(i));
                cost = zeros(1, 2);
                for r = 1:2
                    if r == 1, pS = SA{i}(r) * Q.w + SB{i}(r); else, pS = SA{i}(r) * conj(Q.w) + SB{i}(r); end
                    cost(r) = sum(inpolygon(real(circ), imag(circ), real(pS), imag(pS)));
                end
                refl(i) = cost(1) > 0 && cost(2) < cost(1);
                nAmbRefl = nAmbRefl + (cost(1) > 0 && cost(2) > 0);
            end
            info.reflSource = sprintf('generator rule; %d trials with both options touching the RF circle', nAmbRefl);
        end
        for i = find(refl)'
            aS(i) = SA{i}(2); bS(i) = SB{i}(2);
        end
        fprintf('  reflected S: %.1f%% of trials (%s)\n', 100 * mean(refl), info.reflSource);

        %% image check of the reflection on stimuli whose bitmap matches P (comp sets, last stimulus set)
        info.imgCheck = [NaN NaN];
        folder = containers.Map({'comp2','comp3','comp4','comp_nat','comp_text','comp_back100','comp_half','back_grid4','nat_grid4','back_grid_half_NEW1'}, ...
            {'comp2','comp3','comp4','comp_nat','comp_text','comp_back100','comp_half','back_grid','nat_grid','back_grid_half_NEW'});
        if isKey(folder, ds) && ~strcmp(rule, '9pos')
          try
            sd = [B '_stims' filesep 'monkey' M filesep folder(ds) filesep];
            [uz, iz] = unique(z);
            pick = iz(round(linspace(1, numel(iz), min(40, numel(iz)))));
            nOK = 0; nAgree = 0;
            for i = pick'
                f = sprintf('%s%03d.bmp', sd, z(i));
                if ~isfile(f), continue; end
                I = imread(f); bg = double(I(1, 1, :));
                if strcmp(rule, 'comp') && ~any(strcmp(ds, {'comp_back100','comp_half'}))
                    obj = ~all(abs(double(I) - 127.5) < 3, 3);
                else
                    obj = [];   % scene backgrounds: no simple object mask
                end
                if isempty(obj), continue; end
                pPm = poly2mask(real(aP(i) * TPL(cls(i)).w + bP(i)) + HX, HY - imag(aP(i) * TPL(cls(i)).w + bP(i)), 2 * HY, 2 * HX);
                if sum(pPm(:) & obj(:)) / max(1, sum(pPm(:))) < 0.95, continue; end    % bitmap is another stimulus version
                nOK = nOK + 1;
                Q = TPL(3 - cls(i)); fit = zeros(1, 2);
                for r = 1:2
                    if r == 1, pS = SA{i}(r) * Q.w + SB{i}(r); else, pS = SA{i}(r) * conj(Q.w) + SB{i}(r); end
                    mm = poly2mask(real(pS) + HX, HY - imag(pS), 2 * HY, 2 * HX) & ~pPm;
                    fit(r) = sum(mm(:) & obj(:)) / max(1, sum(mm(:)));
                end
                nAgree = nAgree + ((fit(2) > fit(1)) == refl(i));
            end
            info.imgCheck = [nAgree nOK];
            fprintf('  image check of reflection: %d / %d agree\n', nAgree, nOK);
          catch err
            fprintf('  image check skipped: %s\n', err.message);
          end
        end

        %% sites (V1 arrays 1-8), in the design frame
        site = table(rfch, rfarr, kfit * rfc, kfit * rfr, 'VariableNames', {'ch', 'array', 'c', 'r'});
        site.snr = nan(height(site), 1);
        try
            mn = matfile([B 'monkey' M filesep 'ObjAtt_' S{k, 2} '_normMUA.mat']);
            SNR = mn.SNR;
            site.snr = min(SNR(site.ch, :), [], 2);
        catch
            fprintf('  no SNR available\n');
        end
        fprintf('  %d V1 sites with RF (%d with SNR >= 2)\n', height(site), sum(site.snr >= 2));

        T = table(z, day, fg, cls, cc, cones, pos, arr, aP, bP, aS, bS, refl, trial);
        info.TPL = TPL;
        save(out, 'T', 'site', 'info', '-v7.3');
    end
end

function [c, r, ch, arr, medArr] = cov_rf(M, per, B)
% V1 RF centres (complex, screen px as stored in the RF files, y up) and radii,
% plus the median centre per array as used by the generators (all arrays with files).
D = [B '_stims' filesep 'monkey' M filesep 'RFs' filesep];
c = []; r = []; ch = []; arr = [];
medArr = containers.Map('KeyType', 'double', 'ValueType', 'any');
if M == 'F' || strcmp(per, '2022')
    CH = load([B 'monkey' M filesep 'ObjAtt_RFs.mat']);
end
for a = [1:16 101]
    if M == 'N' && strcmp(per, '2024')
        f = sprintf('%sarray%d_good_rfs_selection_2024.mat', D, a);
        if ~isfile(f), continue; end
        R = load(f); g = logical(R.fin_goods(:));
        chn = 64 * (a - 1) + find(g);
    elseif M == 'N'      % 2022-23 sets: selection files (as the generators and get_good_chns.m), array 3 all good RFs
        f = sprintf('%sarray%d_good_rfs_selection.mat', D, a);
        if a == 5, f = [B '_stims' filesep 'monkeyN' filesep 'comp_back25' filesep 'array5_good_rfs_selection.mat']; end
        if a == 3 || ~isfile(f), f = sprintf('%sarray%d_good_rfs.mat', D, a); end
        if ~isfile(f), continue; end
        R = load(f);
        if isfield(R, 'fin_goods'), g = logical(R.fin_goods(:)); else, g = true(numel(R.centrex), 1); end
        % get_good_chns.m: array_chns{a} = absolute channels of the entries goods(fin_goods), in order
        chn = [];
        if a <= numel(CH.array_chns) && numel(CH.array_chns{a}) == sum(g)
            chn = CH.array_chns{a}(:);
        end
    else
        f = sprintf('%sarray%d_good_rfs.mat', D, a);
        if ~isfile(f), continue; end
        R = load(f); g = true(numel(R.centrex), 1);
        chn = [];
        if numel(CH.array_chns{a}) == numel(R.centrex), chn = CH.array_chns{a}(:); end
    end
    cx = R.centrex(:); cy = R.centrey(:);
    rr = mean([R.szx(:) R.szy(:)], 2) / 2;
    medArr(a) = nanmedian(cx(g)) + 1i * nanmedian(cy(g));
    if a <= 8 && ~isempty(chn)
        c = [c; cx(g) + 1i * cy(g)]; r = [r; rr(g)]; ch = [ch; chn]; arr = [arr; a * ones(numel(chn), 1)]; %#ok<AGROW>
    elseif a <= 8
        fprintf('  [rf] array %d: no channel numbers for %d RFs, skipped\n', a, sum(g));
    end
end
end
