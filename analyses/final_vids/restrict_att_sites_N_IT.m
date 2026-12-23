% RESTRICT_ATT_SITES_N_IT  Nilson IT attention points restricted to the sites of the GC analysis
% (SNR > 0.7, 61 of the 89 sites), so IT follows the same site rule as V1 and V4 (2026-12-23, user:
% attention started mid-arm in the video but at the cue in the GC analysis; the 28 other sites have
% no early T-D near the cue). Reads and writes the 5-ms attention cache of build_att_fine.m.
res = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\';
f = [res 'post_affine_delta_points_allbins_IT_N_stim038_d12_pTD0p050_top5_0p70_allresp_r1203_5ms.mat'];
G = load([res 'grouped_alonggc_polygons_IT_N_stim038_N8_d12_allvis_snr0p70_wdprime.mat']); gs = unique(double(G.G.comboTable.siteIdx));
S = load(f); OUT = S.OUT;
for t = 1:numel(OUT.bins)
    b = OUT.bins(t); n = numel(b.siteIdx); k = ismember(double(b.siteIdx), gs);
    for fn = fieldnames(b)', if size(b.(fn{1}), 1) == n && n > 1, b.(fn{1}) = b.(fn{1})(k, :); end, end
    OUT.bins(t) = b;
end
OUT.meta.siteRule = 'SNR > 0.7 (GC analysis sites)';
save(strrep(f, '_5ms.mat', '_gcsites_5ms.mat'), 'OUT', '-v7.3');
fprintf('N IT attention: %d sites, %d points\n', numel(unique(double(OUT.bins(1).siteIdx))), nnz(OUT.bins(1).stream == 1));
