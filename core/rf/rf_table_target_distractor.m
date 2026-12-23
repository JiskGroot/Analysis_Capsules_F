function T = rf_table_target_distractor(ALLCOORDS, ALLTAB, stimNum, x_rf, y_rf, varargin)
% RF_TABLE_TARGET_DISTRACTOR
% For each RF center: index, x/y in pixels, color at center (yellowArm/purple/gray),
% and whether it is on target arm (t_fig), distractor arm (t_back), or background.
%
% Uses analytic masks from render_stim_with_masks2 (no pixel color read-back).
%
% NEW (2026-02-21):
%   Adds distance (pixels) from RFs that are on gray/background to the nearest
%   yellow or purple pixel:
%       dist_to_nearest_color_px
%
% Options:
%   'ClipToImage'  : true (default). RF centres just outside the image (within
%                    ClipMarginPx) are clamped to the edge and read there (they
%                    land on the grey background). If false, every out-of-bounds
%                    RF is labelled out_of_bounds.
%   'ClipMarginPx' : 100 (default). Centres further outside the image than this,
%                    or NaN, are always labelled out_of_bounds.
%
% FIX (2026-12-10): previously every off-image centre was clamped, so failed RF
% fits thousands of pixels off-screen (Figaro V1 array 1, e.g. y = -4.8e5 px)
% were read at the image edge and could be labelled target/distractor. NaN
% centres were clamped to the corner. ClipToImage=false crashed in sub2ind.

p = inputParser;
p.addParameter('ClipToImage', true, @(b) islogical(b) && isscalar(b));
p.addParameter('ClipMarginPx', 100, @(x) isnumeric(x) && isscalar(x) && x >= 0);
p.parse(varargin{:});
opt = p.Results;

% Render + masks (dots OFF by default inside renderer)
[~, masks, meta] = render_stim_with_masks2(ALLCOORDS, ALLTAB, stimNum);

W = meta.imageSize(1);
H = meta.imageSize(2);

% RF -> pixel coords
x_px = x_rf(:) + W/2;   % e.g. +512
y_px = H/2 - y_rf(:);   % e.g. 384 - y
N = numel(x_px);

% Bounds and sampling indices
inBounds = x_px>=1 & x_px<=W & y_px>=1 & y_px<=H;
if opt.ClipToImage
    m = opt.ClipMarginPx;
    nearImage = x_px >= 1-m & x_px <= W+m & y_px >= 1-m & y_px <= H+m;   % false for NaN
else
    nearImage = inBounds;
end
valid = nearImage;                    % sampled in the masks (in bounds or clamped)
x_s = round(x_px);
y_s = round(y_px);
x_s(valid) = max(1, min(W, x_s(valid)));
y_s(valid) = max(1, min(H, y_s(valid)));

idx = ones(N,1);                       % placeholder for invalid rows, never read
idx(valid) = sub2ind([H W], y_s(valid), x_s(valid));

% (3) Color at RF center
isYellow = valid & masks.yellowArm(idx);
isPurple = valid & masks.purple(idx);

center_color = strings(N,1);
center_color(:) = "gray";
center_color(isYellow) = "yellowArm";
center_color(isPurple) = "purple";
center_color(~valid) = "out_of_bounds";

% (4) Target/distractor/background from arm masks
onTarget     = valid & masks.figArm(idx);   % t_fig arm
onDistractor = valid & masks.backArm(idx);  % t_back arm

assignment = strings(N,1);
assignment(:) = "background";
assignment(onDistractor) = "distractor";
assignment(onTarget)     = "target";
assignment(~valid) = "out_of_bounds";

% Helpful flag: overlaps (junction region might be in both if they overlap)
overlap = onTarget & onDistractor;

% (5) Distance from gray RFs to nearest yellow OR purple pixel (in pixels)
% Requires Image Processing Toolbox (bwdist).
coloredMask = masks.yellowArm | masks.purple;   % HxW logical, 1 where colored
distMap = bwdist(coloredMask);                  % distance to nearest colored pixel

dist_to_nearest_color_px = nan(N,1);
isGrayRF = (center_color == "gray") & inBounds;
dist_to_nearest_color_px(isGrayRF) = distMap(idx(isGrayRF));

% If not clipping, keep out-of-bounds as NaN (already)
% If clipping, a clipped OOB RF will get a distance; if you prefer NaN for OOB even
% when ClipToImage=true, uncomment:
% dist_to_nearest_color_px(~inBounds) = nan;

RF = (1:N).';
T = table(RF, x_px, y_px, center_color, assignment, overlap, inBounds, dist_to_nearest_color_px, ...
    'VariableNames', {'RF','x_px','y_px','center_color','assignment','overlap','inBounds','dist_to_nearest_color_px'});

end