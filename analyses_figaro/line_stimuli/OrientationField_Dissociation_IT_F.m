%% OrientationField_Dissociation_IT_F.m
% Figaro version of OrientationField_Dissociation_IT.
% Uses config_figaro() so input files are read from results/ (Figaro matDir).

Puser        = struct();
Puser.Monkey = 2;
Puser.cfg    = config_figaro();

OrientationField_Dissociation_IT(Puser);
