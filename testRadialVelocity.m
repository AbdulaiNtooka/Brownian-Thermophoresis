clear
clc

par = inputParameters();

geom = stenosisGeometry(par);

mesh = generateMesh(par,geom);

%% --------------------------------------------------------
%% Case 1
%% Constant velocity
%% --------------------------------------------------------

u = ones(par.Nr+1,par.Nz);

v = computeRadialVelocity(u,mesh);

fprintf('Maximum radial velocity = %.3e\n',max(abs(v(:))));