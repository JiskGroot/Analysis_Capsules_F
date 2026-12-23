function [lab, cls, regionOf] = densify_classes(E, g)
% DENSIFY_CLASSES  Class of every dot of an exported frame-data struct (2026-12-10).
%   attention / decoder: classes {'arm1', 'arm2'} = the dots' own arm labels;
%                        regions = the full capsule of each arm (densify_geometry)
%   activity:            classes {'objT', 'objD', 'bg'} = RF centre on the target arm,
%                        on the distractor arm, off the object
% lab(i) = class index of dot i; regionOf{c} = H*W x 1 logical, where class c's new dots go.
xi = min(E.W, max(1, round(E.xs))); yi = min(E.H, max(1, round(E.ys)));
a = g.arm(sub2ind([E.H E.W], yi, xi));
if strcmp(E.kind, 'act')
    cls = {'objT', 'objD', 'bg'};
    lab = 3 * ones(numel(E.xs), 1); lab(a == 1) = 1; lab(a == 2) = 2;
    regionOf = {g.arm(:) == 1, g.arm(:) == 2, g.arm(:) == 0};
else
    cls = {'arm1', 'arm2'};
    lab = E.arm;
    regionOf = {g.arm(:) == 1, g.arm(:) == 2};
end
end
