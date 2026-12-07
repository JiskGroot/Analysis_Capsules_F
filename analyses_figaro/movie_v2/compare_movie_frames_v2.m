% compare_movie_frames_v2.m — contact sheet of old vs movie_v2 frames (Figaro lines)
% Rows: area x kind; columns: old / v2 at a few time points.
res = 'C:\Users\groot2\Documents\belangrijk\2026\Capsules\results\fig_figaro\';
pairs = {
  'V1 activity',  [res 'V1\V1_activity_movie_F_stim038.mp4'], [res 'movie_v2_daycorr\V1\V1_activity_movie_F_stim038.mp4'];
  'V4 activity',  [res 'V4\V4_activity_movie_F_stim038.mp4'], [res 'movie_v2_daycorr\V4\V4_activity_movie_F_stim038.mp4'];
  'IT activity',  [res 'IT\IT_activity_movie_F_stim038_allobj.mp4'], [res 'movie_v2_daycorr\IT\IT_activity_movie_F_stim038_allobj.mp4'];
  'V1 attention', [res 'V1\V1_attentiondiff_movie_postaffine_F_K500_d12_stim038_allvis_snr0p70_wdprime.mp4'], [res 'movie_v2_daycorr\V1\V1_attentiondiff_movie_postaffine_F_K167_d12_stim038_allvis_snr0p70_wdprime.mp4'];
  'V4 attention', [res 'V4\V4_attentiondiff_movie_postaffine_F_K500_d12_stim038_allvis_snr0p70_wdprime.mp4'], [res 'movie_v2_daycorr\V4\V4_attentiondiff_movie_postaffine_F_K167_d12_stim038_allvis_snr0p70_wdprime.mp4'];
  'IT attention', [res 'IT\IT_attentiondiff_movie_postaffine_F_K50_d12_stim038_pTD0p100_top5_0p50.mp4'], [res 'movie_v2_daycorr\IT\IT_attentiondiff_movie_postaffine_F_K17_d12_stim038_pTD0p100_top5_0p50_allresp.mp4']};
tPick = [100 200 350];                         % ms (frame mid-times; 10-ms frames from -200)
fr = round((tPick + 200) / 10);                % frame index (mid of bin k = -195 + 10(k-1))
outDir = [res 'movie_v2_daycorr\'];
for blk = 1:2
    rows = (blk - 1) * 3 + (1:3);
    f = figure('Color', 'w', 'Position', [10 10 1800 1100], 'Visible', 'off');
    tl = tiledlayout(f, numel(rows), 2 * numel(tPick), 'TileSpacing', 'tight', 'Padding', 'tight');
    for r = rows
        for v = 1:2
            p = pairs{r, v + 1};
            for ti = 1:numel(tPick)
                ax = nexttile(tl, ((r - rows(1)) * 2 * numel(tPick)) + (ti - 1) * 2 + v);
                if exist(p, 'file') == 2
                    vr = VideoReader(p);  k = min(fr(ti), vr.NumFrames);
                    imshow(read(vr, k), 'Parent', ax);
                else
                    axis(ax, 'off');  text(ax, 0.5, 0.5, 'missing', 'HorizontalAlignment', 'center');
                end
                vs = {'old', 'v2'};
                title(ax, sprintf('%s %s, %d ms', pairs{r, 1}, vs{v}, tPick(ti)), 'FontSize', 8);
            end
        end
    end
    exportgraphics(f, sprintf('%scompare_old_v2_%d.png', outDir, blk), 'Resolution', 110);
end
disp('done');
