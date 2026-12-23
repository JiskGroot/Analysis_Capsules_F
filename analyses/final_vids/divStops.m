function [ck, tk] = divStops()
% DIVSTOPS  Colour stops of the signed activity scale (style_frame, S.signed).
% tk in [-1 1]: -1 = strongest suppression (E.bot), 0 = spontaneous, +1 = E.top.
% Lightness falls with |value| on both sides; hue gives the sign (blue below,
% yellow -> red above), so weak units stay visible as pale dots.
ck = [0.03 0.28 0.78;     % -1   deep blue
      0.25 0.56 0.98;     % -0.6
      0.70 0.84 1.00;     % -0.25 pale blue
      0.95 0.95 0.93;     %  0    neutral pale
      1.00 0.92 0.60;     % +0.25 pale yellow
      1.00 0.60 0.12;     % +0.55 orange
      0.88 0.18 0.05;     % +0.8  red
      0.55 0.00 0.00];    % +1    deep red
tk = [-1 -0.6 -0.25 0 0.25 0.55 0.8 1];
end
