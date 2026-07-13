clear
clc

par = inputParameters();

geom = stenosisGeometry(par);

mesh = generateMesh(par,geom);

prop = hybridProperties(par);

prop.muEff = cassonViscosity(prop.mu_hnf,par.beta);

% Select one axial station
j = round(par.Nz/2);

r = mesh.r(:,j);

[a,b,c] = assembleMomentumMatrix(r,par,prop);

fprintf('First interior coefficients:\n\n');

fprintf('a(2) = %e\n',a(2));
fprintf('b(2) = %e\n',b(2));
fprintf('c(2) = %e\n',c(2));

fprintf('\nBoundary rows:\n\n');

fprintf('Centreline: b(1)=%.1f  c(1)=%.1f\n', ...
        b(1),c(1));

fprintf('Wall:       b(N)=%.1f\n',b(end));