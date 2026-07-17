function p = bmp_path(stimDir, stimIdx)
% Return full path to the bitmap for stimulus stimIdx.
% Tries BMP_N.BMP (local folders) first, then NNN.bmp (vs03 comp1 folders).
p = fullfile(stimDir, sprintf('BMP_%d.BMP', stimIdx));
if ~exist(p, 'file')
    p = fullfile(stimDir, sprintf('%03d.bmp', stimIdx));
end
end
