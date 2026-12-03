function thr = jl_snr_thr(M, DS) %#ok<INUSD>
% JL_SNR_THR  Site SNR cut: Nilson 0.70 (lines pipeline and thick2 decoders);
% Figaro 0.10 (his SNR values are lower; same cut as the thick2 F decoders,
% used for both of his datasets).
if upper(M) == 'F', thr = 0.10; else, thr = 0.70; end
end
