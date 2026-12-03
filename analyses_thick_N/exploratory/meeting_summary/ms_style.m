function S = ms_style()
% Shared look for the meeting-summary figures (ms_fig*.m).
S.root   = 'C:/Users/groot2/Documents/belangrijk/2026/Capsules/';
S.outDir = fullfile(S.root, 'meeting_summary');
if ~exist(S.outDir, 'dir'), mkdir(S.outDir); end
S.font   = 'Arial';
S.ink    = [0.15 0.15 0.15];
S.grey   = [0.60 0.60 0.60];
S.light  = [0.85 0.85 0.85];
S.tier   = [0.72 0.72 0.72; 0.40 0.40 0.40; 0.05 0.05 0.05];   % thin / medium / thick
S.en     = [0.10 0.35 0.65];      % elastic net
S.sd     = [0.62 0.62 0.62];      % previous signed (LDA) decoder
S.mk     = struct('N', [0.13 0.40 0.70], 'F', [0.85 0.45 0.10]);
S.fast   = [0.90 0.40 0.15];
S.slow   = [0.10 0.25 0.50];
S.obj    = [0.184 0.435 0.710];   % object-oriented  #2F6FB5
S.fld    = [0.784 0.392 0.118];   % attentional field #C8641E
S.rf     = [0.78 0.26 0.29];
S.area   = {'V1', 'V4', 'IT'};
end
