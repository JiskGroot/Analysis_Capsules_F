function rf = fig4_proj_rf(M, FRAME)
% RF centre per V1 channel (512 x 2; screen pixels, centre origin, y up),
% as used by the stimulus generators. NaN for channels without a good RF.
%   N: _stims/monkeyN/RFs/arrayX_good_rfs_selection_2024.mat (64 entries,
%      fin_goods marks the good ones)
%   F: _stims/monkeyF/RFs/arrayX_good_rfs.mat lists only the good channels;
%      their channel numbers come from monkeyF/ObjAtt_RFs.mat (array_chns,
%      Paolo's get_good_chns_F.m). Scaled by 38.05 / 44.82 (pixels per degree
%      F / N) as in make_randatab_shapes_nat_9pos.m. The array_X_good_rfs.mat
%      files (with underscore) have corrupted centres and are not used.
% FRAME = 'true' (default) or 'design'. The F RF files store y pointing DOWN
%   (dataset_pooling/rf_frame_check.m: onset response vs RF coverage, r 0.74
%   flipped vs 0.54 as stored; RFs_GAC (2025, y up) agrees with the flip).
%   The 2024 generators read y as up, so 'design' gives the RF the stimuli
%   were built around (the vertical mirror image) and 'true' gives where the
%   RFs really are (y flipped). Scale 0.849 is kept: the true scale is 0.85.
if nargin < 2, FRAME = 'true'; end
B = [char([92 92]) strjoin({'vs03', 'vs03-vandc-2', 'Object_attention', 'Shapes'}, filesep) filesep];
rf = nan(512, 2);
if M == 'F'
    CH = load([B 'monkeyF' filesep 'ObjAtt_RFs.mat']);
end
for a = 1:8
    ch = 64 * (a - 1) + (1:64);
    if M == 'N'
        f = [B '_stims' filesep 'monkeyN' filesep 'RFs' filesep sprintf('array%d_good_rfs_selection_2024.mat', a)];
        if ~isfile(f), continue; end
        R = load(f);
        good = logical(R.fin_goods(:));
        rf(ch(good), :) = [R.centrex(good)', R.centrey(good)'];
    else
        f = [B '_stims' filesep 'monkeyF' filesep 'RFs' filesep sprintf('array%d_good_rfs.mat', a)];
        if ~isfile(f), continue; end
        R = load(f);
        chn = CH.array_chns{a};
        assert(numel(chn) == numel(R.centrex), 'array %d: %d channels vs %d RFs', a, numel(chn), numel(R.centrex));
        sy = 1; if strcmp(FRAME, 'true'), sy = -1; end
        rf(chn, :) = 38.05 / 44.82 * [R.centrex(:), sy * R.centrey(:)];
    end
end
end
