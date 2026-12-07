%% fig4cd_latency_final.m
% Population modulation latency for Fig. 4c,d with an uncertainty that
% belongs to it. Model: two Gaussians + cumulative Gaussian
% (latencyfit_fixed.m); latency = first time the fit reaches 33% of its
% maximum.
%
% Variants compared on the population mean modulation (site x time from
% fig4cd_v4_it.mat, baseline-corrected):
%   orig   : smooth(40) + 200 ms padded with the late mean (fig4cd_v4_it.m)
%   nosm   : no smoothing, padded
%   raw    : no smoothing, no padding (fit to the measured -200..499 ms only)
% Uncertainty for the chosen variant (FINAL): bootstrap over sites (NBOOT),
% 95% percentile CI, and the bootstrap distribution of IT - V4 per monkey.
%
% Inputs (workspace, optional): FINAL ('raw' | 'nosm' | 'orig'), NBOOT, OUT_DIR
% Output: fig4cd_latency_final.mat

if ~exist('FINAL', 'var'),   FINAL = 'raw'; end
if ~exist('NBOOT', 'var'),   NBOOT = 1000; end
if ~exist('OUT_DIR', 'var'), OUT_DIR = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig4'; end

D = load(fullfile(OUT_DIR, 'fig4cd_v4_it.mat'));
R = D.R;
variants = {'orig', 'nosm', 'raw'};
ws = warning('off', 'all');
L = struct('monkey', {}, 'area', {}, 'lat', {}, 'yf', {}, 'boot', {}, 'ci', {}, 'nFail', {});
for k = 1:numel(R)
    r = R(k);
    tb = r.tb;
    late = tb > 400;
    m = mean(r.modu, 1);
    lat = zeros(1, numel(variants));
    for v = 1:numel(variants)
        lat(v) = popLatency(m, tb, late, variants{v});
    end
    [l0, yf] = popLatency(m, tb, late, FINAL);
    rng(11);
    nS = size(r.modu, 1);
    boot = nan(NBOOT, 1);
    for i = 1:NBOOT
        boot(i) = popLatency(mean(r.modu(randi(nS, nS, 1), :), 1), tb, late, FINAL);
    end
    L(k) = struct('monkey', r.monkey, 'area', r.area, 'lat', l0, 'yf', yf, 'boot', boot, ...
        'ci', prctile(boot, [2.5 97.5]), 'nFail', sum(isnan(boot)));
    fprintf('%s %s: orig %3.0f | no smoothing %3.0f | raw %3.0f ms ; %s: %3.0f [%3.0f %3.0f] (boot SD %.1f, %d fails)\n', ...
        r.monkey, r.area, lat, FINAL, l0, L(k).ci, std(boot, 'omitnan'), L(k).nFail);
end
warning(ws);

% IT - V4 per monkey (independent bootstraps of the two areas)
for mk = 'NF'
    v4 = L(strcmp({L.monkey}, mk) & strcmp({L.area}, 'V4'));
    it = L(strcmp({L.monkey}, mk) & strcmp({L.area}, 'IT'));
    d = it.boot - v4.boot;
    fprintf('monkey %s: IT - V4 = %+.0f ms [%+.0f %+.0f], P(two-sided) = %.3f\n', mk, it.lat - v4.lat, ...
        prctile(d, [2.5 97.5]), 2 * min(mean(d >= 0, 'omitnan'), mean(d <= 0, 'omitnan')));
end
save(fullfile(OUT_DIR, 'fig4cd_latency_final.mat'), 'L', 'FINAL', 'NBOOT');

function [lat, yfit] = popLatency(m, tb, late, variant)
t = tb / 1000;
y = m(:);
switch variant
    case 'orig'
        y = smooth(y, 40); y = [y; repmat(mean(y(late)), 200, 1)]; t = (tb(1):tb(end) + 200) / 1000;
    case 'nosm'
        y = [y; repmat(mean(y(late)), 200, 1)]; t = (tb(1):tb(end) + 200) / 1000;
end
try
    [lat, ~, ~, ~, yf] = latencyfit_fixed(y, t);
    lat = lat * 1000;
    yfit = yf(1:numel(tb));
catch
    lat = NaN; yfit = nan(1, numel(tb));
end
end
