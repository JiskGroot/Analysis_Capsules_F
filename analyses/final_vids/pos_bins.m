function PB = pos_bins(N0, gN, F0, gF, fr)
% POS_BINS  Where Figaro's new activity dots should go so the combined (real + new) dots
% follow Nilson's spatial distribution (2026-12-10, user: "the location of the new units
% looks similar to the distribution of Nilson").
% Every pixel gets a bin in object-relative coordinates (obj_coords: nearest arm, position
% along the arm in 0.1 steps, signed offset from the arm axis in steps of 1.5 half
% widths). Per class (objT, objD, bg) and bin: target = fr x Nilson real RFs in the bin,
% shortfall = max(0, target - Figaro real RFs in the bin). densify_export (PosBins)
% then draws new-dot positions with P(pixel) ~ shortfall(bin) / valid pixels in bin.
% PB.(class).bin  H*W x 1 bin index;  PB.(class).short  nBins x 1 shortfall
tE = [-Inf -1 -0.5 -0.25 0:0.1:1 1.25 1.5 2 Inf];
pE = [-Inf -12:1.5:12 Inf];
nT = numel(tE) - 1; nP = numel(pE) - 1; nB = 2 * nT * nP;
CN = obj_coords(gN, N0.H, N0.W); CF = obj_coords(gF, F0.H, F0.W);
binN = binOf(CN, tE, pE, nT, nP); binF = binOf(CF, tE, pE, nT, nP);
[labN, cls] = densify_classes(N0, gN); labF = densify_classes(F0, gF);
iN = pix(N0); iF = pix(F0);
PB = struct();
for c = 1:numel(cls)
    rN = ~N0.isSyn & labN == c; rF = ~F0.isSyn & labF == c;
    cN = accumarray(binN(iN(rN)), 1, [nB 1]);
    cF = accumarray(binF(iF(rF)), 1, [nB 1]);
    PB.(cls{c}).bin = binF;
    PB.(cls{c}).short = max(0, fr * cN - cF);
end
end

function b = binOf(C, tE, pE, nT, nP)
[~, ~, it] = histcounts(C.t, tE); [~, ~, ip] = histcounts(C.p, pE);
b = (C.a - 1) * nT * nP + (it - 1) * nP + ip;
end

function i = pix(E)
i = sub2ind([E.H E.W], min(E.H, max(1, round(E.ys))), min(E.W, max(1, round(E.xs))));
end
