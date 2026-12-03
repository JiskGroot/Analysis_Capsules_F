function E = jl_load_err(D)
% JL_LOAD_ERR  Binned error trials (10-ms bins, same channels as D.X) for the
% dataset loaded by jl_load.
%   Nilson: error trials are in the extracted normMUA (ALLMAT col9 = -1).
%   Figaro: error trials were re-extracted from the raw recordings by
%           extract_err_F.m and normalised with Paolo's per-day parameters
%           from the correct trials (results_thick/joint_analyses/err_F_<DS>.mat).
% Output fields: X (nCh x nErr x nB), stim, day.

cacheFile = fullfile(D.outDir, sprintf('cache_err_%s_%s.mat', D.M, D.DS));
if D.M == 'N'
    if ~isfile(cacheFile)
        if strcmp(D.DS, 'lines'), f = 'ObjAtt_lines_normMUA.mat'; tf = 'ObjAtt_lines_MUA_trials.mat';
        else,                     f = 'ObjAtt_lines_normMUA_thick2.mat'; tf = 'ObjAtt_lines_MUA_trials_thick2.mat'; end
        m2 = matfile(fullfile(D.monkeyDir, tf));  tbms = double(m2.tb);  tbms = tbms(:)';
        errRows = find(D.A(:, 9) == -1);
        m1 = matfile(fullfile(D.monkeyDir, f));
        EDGES = -200:10:500;  nB = numel(EDGES) - 1;  binIdx = discretize(tbms, EDGES);
        nCh = size(D.X, 1);
        X = zeros(nCh, numel(errRows), nB, 'single');  t0 = tic;
        for b = 0:(nCh / 32 - 1)
            rr = b*32 + (1:32);
            raw = m1.normMUA(rr, :, :);  raw = raw(:, errRows, :);
            for kb = 1:nB, X(rr, :, kb) = single(mean(raw(:, :, binIdx == kb), 3)); end
            fprintf('  err chunk %d/%d (%.0f s)\n', b + 1, nCh / 32, toc(t0));
        end
        stim = D.A(errRows, 1);  day = D.A(errRows, D.dayCol);
        save(cacheFile, 'X', 'stim', 'day', 'errRows', '-v7.3');
    end
    E = load(cacheFile);
else
    f = fullfile(D.outDir, sprintf('err_F_%s.mat', D.DS));
    assert(isfile(f), 'Run extract_err_F.m first (%s missing).', f);
    S = load(f, 'Xb', 'errStim', 'errDay');
    E = struct('X', S.Xb, 'stim', S.errStim(:), 'day', S.errDay(:));
end
fprintf('[%s %s] %d error trials\n', D.M, D.DS, size(E.X, 2));
end
