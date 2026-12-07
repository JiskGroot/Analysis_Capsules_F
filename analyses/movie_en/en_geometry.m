function GG = en_geometry(monkey, area)
%EN_GEOMETRY Site geometry (Tall), stimulus coordinates and the 3-window
% response summary used by the movie projection, per monkey and area.
%   GG.Tall, GG.ALLCOORDS, GG.ALLTAB, GG.globalRows, GG.R3 (sites sliced)
cfg = config();
switch monkey
    case 'N'
        switch area
            case 'V1'
                G = load(fullfile(cfg.matDir, 'Tall_V1_lines_N.mat'), 'Tall_V1');
                Tall = G.Tall_V1;
                Sgeo = load(fullfile(cfg.logsDir, 'ObjAtt_lines_monkeyN_20220201_B1'), 'ALLCOORDS');
                ALLCOORDS = Sgeo.ALLCOORDS;
                Srt = load(fullfile(cfg.logsDir, 'RTAB384.mat'), 'RTAB384');
                ALLTAB = Srt.RTAB384;
                globalRows = (1:512)';
            otherwise
                G = load(fullfile(cfg.matDir, sprintf('Tall_%s_lines_N.mat', area)));
                Tall = G.(['Tall_' area]);
                ALLCOORDS = G.ALLCOORDS;
                if isfield(G, 'RTAB384')
                    ALLTAB = G.RTAB384;
                else
                    ALLTAB = G.ALLTAB; % Tall_IT_lines_N
                end
                globalRows = G.RFrange(:);
        end
        R3 = load_capsules_struct_exclusion_aware( ...
            fullfile(cfg.matDir, 'SNR_capsules_N_d12.mat'), "N", 'cfg', cfg);
    case 'F'
        % Figaro lines geometry (216 stimuli) lives in results/, as in movie_v2
        G = load(fullfile(cfg.resultsDir, sprintf('Tall_%s_lines_F.mat', area)));
        Tall = G.(['Tall_' area]);
        [~, order] = sort([Tall.stimNum]);
        Tall = Tall(order);
        assert(numel(Tall) == 216, 'Expected 216 Figaro stimuli.');
        if strcmp(area, 'V1')
            G4 = load(fullfile(cfg.resultsDir, 'Tall_V4_lines_F.mat'), 'ALLCOORDS', 'ALLTAB');
            ALLCOORDS = G4.ALLCOORDS;
            ALLTAB = G4.ALLTAB;
            globalRows = (1:512)';
        else
            ALLCOORDS = G.ALLCOORDS;
            ALLTAB = G.ALLTAB;
            globalRows = G.RFrange(:);
        end
        S = load(fullfile(cfg.resultsDir, 'SNR_capsules_F_d12.mat'), 'R');
        R3 = S.R;
end
assert(height(Tall(1).T) == numel(globalRows), 'Geometry rows and sites differ.');
R3.meanAct = R3.meanAct(globalRows, :, :);
R3.meanSqAct = R3.meanSqAct(globalRows, :, :);
if ismatrix(R3.nTrials) && size(R3.nTrials, 1) >= max(globalRows)
    R3.nTrials = R3.nTrials(globalRows, :);
end
GG = struct('Tall', {Tall}, 'ALLCOORDS', {ALLCOORDS}, 'ALLTAB', {ALLTAB}, ...
    'globalRows', {globalRows}, 'R3', {R3});
end
