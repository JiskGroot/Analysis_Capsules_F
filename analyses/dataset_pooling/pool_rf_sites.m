function S = pool_rf_sites(M, per, arrays)
% RF centres and radii of the sites on ARRAYS, as stored in the Shapes RF
% files (no scaling, no sign change: F files store y DOWN, see
% rf_frame_check.m), with their absolute channel numbers. Same rules as
% cov_rf in cov_build.m:
%   N 2024 sets: arrayX_good_rfs_selection_2024.mat, channels from fin_goods
%   N 2022-23:   arrayX_good_rfs_selection.mat (array 5 from comp_back25,
%                array 3 all good RFs); channels from ObjAtt_RFs array_chns
%   F:           arrayX_good_rfs.mat; channels from ObjAtt_RFs array_chns
% Arrays whose RF list cannot be matched to channel numbers are skipped.
% Output: table ch, array, c (complex, file coordinates), r (file units)
B = [char([92 92]) strjoin({'vs03','vs03-vandc-2','Object_attention','Shapes'}, filesep) filesep];
D = [B '_stims' filesep 'monkey' M filesep 'RFs' filesep];
c = []; r = []; ch = []; arr = [];
if M == 'F' || ~strcmp(per, '2024'), CH = load([B 'monkey' M filesep 'ObjAtt_RFs.mat']); end
for a = arrays(:)'
    chn = [];
    if M == 'N' && strcmp(per, '2024')
        f = sprintf('%sarray%d_good_rfs_selection_2024.mat', D, a);
        if ~isfile(f), continue; end
        R = load(f); g = logical(R.fin_goods(:)); chn = 64 * (a - 1) + find(g);
    elseif M == 'N'
        f = sprintf('%sarray%d_good_rfs_selection.mat', D, a);
        if a == 5, f = [B '_stims' filesep 'monkeyN' filesep 'comp_back25' filesep 'array5_good_rfs_selection.mat']; end
        if a == 3 || ~isfile(f), f = sprintf('%sarray%d_good_rfs.mat', D, a); end
        if ~isfile(f), continue; end
        R = load(f);
        if isfield(R, 'fin_goods'), g = logical(R.fin_goods(:)); else, g = true(numel(R.centrex), 1); end
        if a <= numel(CH.array_chns) && numel(CH.array_chns{a}) == sum(g), chn = CH.array_chns{a}(:); end
    else
        f = sprintf('%sarray%d_good_rfs.mat', D, a);
        if ~isfile(f), continue; end
        R = load(f); g = true(numel(R.centrex), 1);
        if a <= numel(CH.array_chns) && numel(CH.array_chns{a}) == numel(R.centrex), chn = CH.array_chns{a}(:); end
    end
    if isempty(chn), fprintf('  [rf] %s array %d: %d RFs without channel numbers, skipped\n', M, a, sum(g)); continue; end
    cx = R.centrex(:); cy = R.centrey(:); rr = mean([R.szx(:) R.szy(:)], 2) / 2;
    c = [c; cx(g) + 1i * cy(g)]; r = [r; rr(g)]; ch = [ch; chn]; arr = [arr; a * ones(numel(chn), 1)]; %#ok<AGROW>
end
S = table(ch, arr, c, r, 'VariableNames', {'ch', 'array', 'c', 'r'});
end
