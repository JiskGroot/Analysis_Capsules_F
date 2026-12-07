function R = load_rf_N(SRC, varargin)
% LOAD_RF_N  Monkey N RFs for all 1024 channels, in degrees, from one source.
%   R = load_rf_N('things')  THINGS fits (data/data_mat_thick/THINGS_RF1s_N.mat),
%       px -> deg at 28.9 px/deg; size = mean of the x/y widths (the THINGS
%       "size"; ~2.2-2.3 x the sparse-noise sigma in V1/V4, i.e. ~FWHM).
%       Selection = analyses/exploratory/RFs.m: finite, widths > 0,
%       |x|,|y| <= 200 px. Channels without a fit are NaN in the file itself.
%   R = load_rf_N('sn')      Maureen's sparse-noise map
%       (maureen_mapping/20250131_monkeyN_sparsenoise_RF.mat): Gaussian-fit
%       centres (deg) and sigma (RF.sizex/y, deg); size = FWHM = 2.355 sigma so
%       it is on the THINGS scale. Selection = compare_rf_datasets_N.m: finite,
%       sigma > 0, eccentricity <= 12 deg; plus Gaussian fit r^2 (RF.rs) >= RS_MIN
%       (default 0.5; 0 = off). Mapping grid x -4.5..15.5, y -14.5..4.5 deg.
% Options: 'PPD' (28.9, THINGS), 'MAXPX' (200), 'RS_MIN' (0.5), 'MAXECC' (12)
% Output struct: c (complex centre, deg), sz (deg), keep, nFit, label, tag, box ([x0 x1 y0 y1] or [])

p = inputParser;
p.addParameter('PPD', 28.9); p.addParameter('MAXPX', 200); p.addParameter('RS_MIN', 0.5); p.addParameter('MAXECC', 12);
p.parse(varargin{:}); o = p.Results;
ROOT = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\';
R = struct();
switch lower(SRC)
    case 'things'
        T = load(fullfile(ROOT, 'data', 'data_mat_thick', 'THINGS_RF1s_N.mat'));
        xpx = double(T.all_centrex(:)); ypx = double(T.all_centrey(:)); sx = double(T.all_szx(:)); sy = double(T.all_szy(:));
        R.nFit = isfinite(xpx) & isfinite(ypx) & isfinite(sx) & isfinite(sy) & sx > 0 & sy > 0;
        R.keep = R.nFit & abs(xpx) <= o.MAXPX & abs(ypx) <= o.MAXPX;
        R.c = (xpx + 1i * ypx) / o.PPD; R.sz = (sx + sy) / 2 / o.PPD;
        R.label = sprintf('THINGS fits, |x|,|y| <= %d px (RFs.m rule), %.1f px/deg', o.MAXPX, o.PPD);
        R.tag = ''; R.box = [];
    case 'sn'
        S = load(fullfile(ROOT, 'maureen_mapping', '20250131_monkeyN_sparsenoise_RF.mat'));
        gx = S.RF.gauss_centerx(:); gy = S.RF.gauss_centery(:); sx = S.RF.sizex(:); sy = S.RF.sizey(:); rs = S.RF.rs(:);
        R.c = gx + 1i * gy; R.sz = 2.355 * (sx + sy) / 2;
        R.nFit = isfinite(gx) & isfinite(gy) & isfinite(sx) & isfinite(sy) & sx > 0 & sy > 0;
        R.keep = R.nFit & abs(R.c) <= o.MAXECC;
        R.label = sprintf('sparse-noise Gaussian fits (Maureen), ecc <= %d deg', o.MAXECC);
        R.tag = '_sn_all';
        if o.RS_MIN > 0
            R.keep = R.keep & rs >= o.RS_MIN;
            R.label = [R.label sprintf(', fit r^2 >= %.1f', o.RS_MIN)]; R.tag = '_sn';
        end
        R.label = [R.label '; size = FWHM (2.355 \sigma)'];
        R.box = [min(S.gridx(:)) max(S.gridx(:)) min(S.gridy(:)) max(S.gridy(:))] / S.RF.pixperdeg;
    otherwise
        error('SRC must be ''things'' or ''sn''.');
end
end
