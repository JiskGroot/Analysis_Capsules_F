% RUN_EN_MOVIES_F  Decoder movies and gradient analyses, Figaro lines (V1, V4, IT).
%
% Same pipeline as RUN_EN_MOVIES_N (in-sample elastic net, alpha 0.5, lambda
% with maximum in-sample accuracy at 300-500 ms, refit per 10-ms bin on all
% trials, 8-bin sliding average), late colour scale only:
%   weight  : sliding-average decoder weight per site
%   tdq     : T - D per site x quartet (position-specific)
%   contrib : raw weight x tdq (the site's share of the decoder's T - D score)
% plus the onset-vs-distance analysis and the sliding-window scan.
% Input: en_base_F (Figaro trials/sites/roles as in Attention_decoding_Figaro_capsules).

M = 'F';
StillCentres = [80 120 160 200 240 300 400];

PP = en_paths(M);
if ~isfile(PP.baseFile)
    en_base_F();
end
enFile = fullfile(PP.outDir, 'en_timeresolved_F_bin10_ma8_insample.mat');
if ~isfile(enFile)
    en_movie_compute_N('Monkey', M, 'Hyper', 'insample', 'DoCV', false, 'SaveFile', enFile);
end

values = {'weight', 'tdq', 'contrib'};
MM = struct();
for a = 1:numel(PP.areas)
    for v = 1:numel(values)
        MM.(PP.areas{a}).(values{v}) = en_movie_render_N('Monkey', M, ...
            'Area', PP.areas{a}, 'Value', values{v}, 'EnFile', enFile, 'Scale', 'late');
    end
end
en_movie_summary_N(enFile, MM, StillCentres, PP.outDir, {'tdq', 'contrib'}, '_contrib');
en_gradient_N('Monkey', M, 'Hyper', 'insample');
en_window_scan_N('Monkey', M, 'Hyper', 'insample');
