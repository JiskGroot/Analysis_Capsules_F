function r = nilson_reach(EN, gN)
% NILSON_REACH  Largest distance (px) from the object of any real RF in the Nilson
% export EN (gN = densify_geometry of the Nilson attention export). Used as the
% far-RF cutoff for the Figaro movies of the same area (drop_far_rfs).
r0 = ~EN.isSyn;
xi = min(EN.W, max(1, round(EN.xs(r0)))); yi = min(EN.H, max(1, round(EN.ys(r0))));
r = max(gN.dObj(sub2ind([EN.H EN.W], yi, xi)));
end
