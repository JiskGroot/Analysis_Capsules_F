% diag_lag_F.m  - lag scan of one validation trial vs ALLMUA (20240402 B1)
Fs = 30000; pre = 0.2; post = 0.5; nWin = 21000; nPad = 30000;
rawRoot = '//vs03/vs03-vandc-2/Object_attention/Shapes/monkeyF/'; dt='20240402'; b=1;
L = load([rawRoot '_logs/ObjAtt_lines_monkeyF_20240402_B1.mat'], 'MAT'); MAT = L.MAT;
cIdx = find(MAT(:,end) > 0); tr = cIdx(10); row = 10;
m2 = matfile('C:/Users/groot2/Documents/belangrijk/2026/Capsules/data/Figaro/ObjAtt_lines_MUA_trials.mat');
A0 = squeeze(m2.ALLMUA(:, row, :));   % 1024 x 700
Mp = load('//vs03/vs03-vandc-1/Latents/Passive_Fixation/monkeyN/_logs/1024chns_mapping_20220105.mat', 'mapping'); mapping = Mp.mapping(:);
N = 2; Fn = Fs/2; [Bb, Ab] = butter(N, [500 5000]/Fn); [Bl, Al] = butter(N, 200/Fn, 'low');
notch = cell(10,2); for i=1:5, [notch{i,1},notch{i,2}] = butter(N,[(50*i-5) (50*i+5)]/Fn,'stop'); [notch{5+i,1},notch{5+i,2}] = butter(N,[(60*i-5) (60*i+5)]/Fn,'stop'); end
nspLoc = fullfile(tempdir, 'errF_nsp', 'NSP1.ns6');
copyfile(sprintf('%s%s/Block_%d/NSP-instance1_B%03d.ns6', rawRoot, dt, b, b), nspLoc);
[ts, ch1, ch15] = read_nsp(nspLoc);
temp = smooth(double(ch1),100); tt = 1+find(diff(temp)>300); it = [1; diff(tt) > Fs/200]; Trials = tt(it>0);
f = find(abs(double(ch15(Trials(tr):Trials(tr)+20999))) > 1e4, 1);
onTs = ts(Trials(tr)+f);
fid = fopen(sprintf('%s%s/Block_%d/Hub1-instance1_B%03d.ns6', rawRoot, dt, b, b), 'r', 'ieee-le');
[hdr, nCh, nPk] = nsx_layout(fid); pk = 13 + 2*nCh;
j = find_packet(fid, hdr, pk, nPk, onTs);
j0 = j - 6000 - nPad; fseek(fid, hdr + (j0-1)*pk, 'bof'); raw = fread(fid, [pk, nWin + 2*nPad], 'uint8=>uint8'); fclose(fid);
S = double(reshape(typecast(reshape(raw(14:end,:),[],1),'int16'), nCh, []))';
Mf = mua_v2(S, Bb, Ab, Bl, Al, notch);
mi = mapping(1:256);
A1 = A0(1:256, :);
lags = -150:150; r = nan(size(lags));
for li = 1:numel(lags)
  seg = Mf(nPad + lags(li) + (1:nWin), :); Y = seg(1:30:end, mi)';
  rr = arrayfun(@(c) corr(Y(c,:)', A1(c,:)'), 1:256); r(li) = median(rr, 'omitnan');
end
[rb, ib] = max(r); fprintf('lag 0: r=%.4f ; best lag %d samples (%.2f ms): r=%.4f\n', r(lags==0), lags(ib), lags(ib)/30, rb);
fprintf('NSP idx onset %d, hub packet %d, diff %d; ts nsp %d hub-first %d\n', Trials(tr)+f, j, j-(Trials(tr)+f), onTs, typecast(raw(2:9,nPad+6001),'uint64'));
% also: index-based alignment (Paolo style: same sample index in hub as in NSP)
fid = fopen(sprintf('%s%s/Block_%d/Hub1-instance1_B%03d.ns6', rawRoot, dt, b, b), 'r', 'ieee-le');
jI = Trials(tr)+f; fseek(fid, hdr + (jI-6000-nPad-1)*pk, 'bof'); raw = fread(fid, [pk, nWin+2*nPad], 'uint8=>uint8'); fclose(fid);
S = double(reshape(typecast(reshape(raw(14:end,:),[],1),'int16'), nCh, []))'; Mf2 = mua_v2(S, Bb, Ab, Bl, Al, notch);
for li = 1:numel(lags)
  seg = Mf2(nPad + lags(li) + (1:nWin), :); Y = seg(1:30:end, mi)';
  rr = arrayfun(@(c) corr(Y(c,:)', A1(c,:)'), 1:256); r(li) = median(rr, 'omitnan');
end
[rb, ib] = max(r); fprintf('INDEX align: lag 0 r=%.4f ; best lag %d (%.2f ms) r=%.4f\n', r(lags==0), lags(ib), lags(ib)/30, rb);

%% ---------------------------------------------------------------------------------
function M = mua_v2(S, Bb, Ab, Bl, Al, notch)
M = filtfilt(Bb, Ab, S);
M = filtfilt(Bl, Al, abs(M));
for i = 1:size(notch, 1), M = filtfilt(notch{i, 1}, notch{i, 2}, M); end
end

function [ts, ch1, ch15] = read_nsp(f)
fid = fopen(f, 'r', 'ieee-le');
[hdr, nCh, nPk] = nsx_layout(fid);
pk = 13 + 2 * nCh;
fseek(fid, hdr + 1, 'bof');   ts = fread(fid, nPk, 'uint64=>uint64', pk - 8);
fseek(fid, hdr + 13, 'bof');  ch1 = fread(fid, nPk, 'int16=>int16', pk - 2);
fseek(fid, hdr + 13 + 28, 'bof');  ch15 = fread(fid, nPk, 'int16=>int16', pk - 2);
fclose(fid);
end

function [hdr, nCh, nPk] = nsx_layout(fid)
fseek(fid, 0, 'bof');
id = fread(fid, 8, '*char')';  assert(strcmp(id, 'BRSMPGRP'), 'Not an NSx 3.0 file');
fseek(fid, 10, 'bof');  hdr = fread(fid, 1, 'uint32');
fseek(fid, 310, 'bof');  nCh = fread(fid, 1, 'uint32');          % ChannelCount (NSx 3.0 basic header)
fseek(fid, 0, 'eof');  bytes = ftell(fid);
pk = 13 + 2 * nCh;  nPk = (bytes - hdr) / pk;
assert(nPk == round(nPk), 'File is not one-sample-per-packet');
fseek(fid, hdr + 9, 'bof');  np = fread(fid, 1, 'uint32');  assert(np == 1, 'Packets hold %d samples', np);
end

function j = find_packet(fid, hdr, pk, nPk, target)
lo = 1;  hi = nPk;
while lo < hi
    mid = floor((lo + hi) / 2);
    fseek(fid, hdr + (mid - 1) * pk + 1, 'bof');
    t = fread(fid, 1, 'uint64=>uint64');
    if t < target, lo = mid + 1; else, hi = mid; end
end
j = lo;
end
