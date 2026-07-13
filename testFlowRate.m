clear
clc

par = inputParameters();

geom = stenosisGeometry(par);

mesh = generateMesh(par,geom);

u = zeros(par.Nr+1,par.Nz);

for j = 1:par.Nz

    R = geom.R(j);

    r = mesh.r(:,j);

    % Dimensionless parabolic profile
    u(:,j) = 1 - (r./R).^2;

end

flow = computeFlowRate(u,mesh);

fprintf('\n');
fprintf('Mean Flow Rate = %.6f\n',flow.Qmean);
fprintf('Maximum Flow   = %.6f\n',flow.Qmax);
fprintf('Minimum Flow   = %.6f\n',flow.Qmin);