function [m, ci] = ms_bootmean(Y, mk, nBoot)
% Column means of Y (units x conditions) with a 95% bootstrap CI, units resampled
% within monkey (mk). NaNs are ignored per column.
if nargin < 3, nBoot = 2000; end
rs = RandStream('mt19937ar', 'Seed', 7);
m = mean(Y, 1, 'omitnan');
B = nan(nBoot, size(Y, 2));
grp = unique(mk(:))';
for b = 1:nBoot
    idx = [];
    for g = grp
        k = find(mk == g);
        idx = [idx; k(randi(rs, numel(k), numel(k), 1))]; %#ok<AGROW>
    end
    B(b, :) = mean(Y(idx, :), 1, 'omitnan');
end
ci = prctile(B, [2.5 97.5], 1);
end
