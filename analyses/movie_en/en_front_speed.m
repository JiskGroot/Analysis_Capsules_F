function T = en_front_speed(varargin)
%EN_FRONT_SPEED How fast does the attention front travel in the movies, and
% does the sliding-window length (or the value shown) change it? (2026-12-02)
%
% For each monkey x area x value x window length L (10-ms bins):
%   - the frame values exactly as the movie draws them (en_movie_render_N
%     without rendering, then the same KNN smoothing and stream routing);
%   - every drawn point gets its distance from the junction (stimulus widths,
%     from the affine map x,y -> along of the unsmoothed points);
%   - points are split in distance bins along the target arm;
%   - "value" timing: half-rise of the mean drawn value per bin (pre 0, late 1);
%   - "visible" timing: first window centre where >= VisFrac of the bin's points
%     are above the movie's visibility threshold, for 2 frames in a row
%     (= when that part of the curve lights up in the movie);
%   - slope of timing vs distance (ms per width) and far - near difference.
% Output: table T, printed, and results/movie_en_<M>/front_speed_<tag>.mat

p = inputParser;
p.addParameter('Monkeys', {'N', 'F'});
p.addParameter('Areas', {'V1', 'V4', 'IT'});
p.addParameter('Values', {'contrib', 'tdq'});
p.addParameter('MAList', [1 2 4 8]);
p.addParameter('DistEdges', [0 2 4 6 8 10 14]);
p.addParameter('VisFrac', 0.25);
p.addParameter('Tag', 'scan');
p.parse(varargin{:});
o = p.Results;
stimOf = struct('N', 38, 'F', 37);

rows = {};
for mi = 1:numel(o.Monkeys)
    M = o.Monkeys{mi};
    PP = en_paths(M);
    enFile = fullfile(PP.outDir, sprintf('en_timeresolved_%s_bin10_ma8_insample.mat', M));
    for ai = 1:numel(o.Areas)
        area = o.Areas{ai};
        if ~ismember(area, PP.areas), continue; end
        Q = en_tdq_N(area, M);
        for vi = 1:numel(o.Values)
            for L = o.MAList
                MM = en_movie_render_N('Monkey', M, 'Area', area, 'Value', o.Values{vi}, ...
                    'EnFile', enFile, 'Scale', 'late', 'MABins', L, 'RenderMovie', false, ...
                    'ExampleStimulus', stimOf.(M));
                R = frontTiming(MM, Q, o);
                fprintf('%s %-2s %-7s %3d ms | value: near %4.0f far %4.0f slope %5.1f ms/w | visible: near %4.0f far %4.0f slope %5.1f ms/w | pre false-vis %.3f | far late vis %.2f\n', ...
                    M, area, o.Values{vi}, 10 * L, R.tVal(1), R.tVal(end), R.slopeVal, ...
                    R.tVis(1), R.tVis(end), R.slopeVis, R.preVis, R.lateVisFar);
                rows(end+1, :) = {M, area, o.Values{vi}, 10 * L, R.tVal, R.tVis, R.slopeVal, R.slopeVis, ...
                    R.tVal(end) - R.tVal(1), R.tVis(end) - R.tVis(1), R.preVis, R.lateVisFar, R.lateVis, MM.threshold, MM.cMax, {R}}; %#ok<AGROW>
            end
        end
    end
end
T = cell2table(rows, 'VariableNames', {'monkey', 'area', 'value', 'windowMs', 'tValue', 'tVisible', ...
    'slopeValue', 'slopeVisible', 'farNearValue', 'farNearVisible', 'preFalseVis', 'lateVisFar', 'lateVisByBin', 'thr', 'cMax', 'curves'});
save(fullfile(fileparts(en_paths('N').outDir), sprintf('front_speed_%s_%s.mat', o.Tag, strjoin(o.Monkeys, ''))), 'T', 'o');
end

function R = frontTiming(MM, Q, o)
OUT = MM.OUT;
nF = numel(OUT.bins);
tt = mean(OUT.meta.timeWindows, 2);
% affine map (x, y) -> along (widths) from the target-stream raw points
g = OUT.bins(1);
along = nan(numel(g.delta), 1);
% decoder index of each point: Q is in decoder-site order; siteIdx is the geometry row
geoToDec = nan(max(double(g.siteIdx)), 1);
geoToDec(Q.siteIndexLocal) = 1:numel(Q.siteIndexLocal);
dIdx = geoToDec(double(g.siteIdx));
okp = isfinite(dIdx) & g.stream(:) == 1;
along(okp) = Q.along(sub2ind(size(Q.along), dIdx(okp), double(g.quartetIdx(okp))));
okp = okp & isfinite(along);
A = [double(g.x_px(okp)) double(g.y_px(okp)) ones(nnz(okp), 1)];
coef = A \ along(okp);
nb = numel(o.DistEdges) - 1;
vMean = nan(nb, nF); vVis = nan(nb, nF);
for f = 1:nF
    [x, y, vS, st] = smooth_post_affine_bin_knn(OUT.bins(f), MM.K, false, []);
    keep = st == 1;
    v = max(0, vS(keep));
    a = [x(keep) y(keep) ones(nnz(keep), 1)] * coef;
    db = discretize(a, o.DistEdges);
    for b = 1:nb
        s = db == b;
        vMean(b, f) = mean(v(s));
        vVis(b, f) = mean(v(s) >= MM.threshold);
    end
end
pre = OUT.meta.timeWindows(:, 2) <= 0;
late = OUT.meta.timeWindows(:, 1) >= 300;
tVal = nan(nb, 1); tVis = nan(nb, 1);
for b = 1:nb
    y = (vMean(b, :) - mean(vMean(b, pre))) / (mean(vMean(b, late)) - mean(vMean(b, pre)));
    tVal(b) = halfRise(y, tt);
    k = find(tt(:)' > 0 & vVis(b, :) >= o.VisFrac & [vVis(b, 2:end) 0] >= o.VisFrac, 1);
    if ~isempty(k), tVis(b) = tt(k); end
end
dc = (o.DistEdges(1:end-1) + o.DistEdges(2:end))' / 2;
R.tVal = tVal; R.tVis = tVis;
R.slopeVal = slope(dc, tVal); R.slopeVis = slope(dc, tVis);
R.preVis = mean(vVis(:, pre), 'all');
R.lateVis = mean(vVis(:, late), 2)';
R.lateVisFar = R.lateVis(end);
R.vMean = vMean; R.vVis = vVis; R.tt = tt; R.dc = dc;
end

function s = slope(x, y)
ok = isfinite(y);
if nnz(ok) < 3, s = NaN; return; end
c = polyfit(x(ok), y(ok), 1);
s = c(1);
end

function t = halfRise(y, tt)
t = NaN;
above = y > 0.5;
for k = find(tt(:)' > 0 & above(:)')
    if k + 2 <= numel(y) && all(above(k:k + 2)) && k > 1
        t = tt(k - 1) + (0.5 - y(k - 1)) / (y(k) - y(k - 1)) * (tt(k) - tt(k - 1));
        return;
    end
end
end
