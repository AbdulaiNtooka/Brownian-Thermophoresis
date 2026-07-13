function model = solveEnergy(model)
%==============================================================
% SOLVEENERGY
%
% Crank-Nicolson solver for the energy equation.
%
%==============================================================

par = model.par;
mesh = model.mesh;
prop = model.prop;

thetaOld = model.fields.theta;
thetaNew = thetaOld;

u = model.fields.u;
v = model.fields.v;
phi = model.fields.phi;

Nz = mesh.Nz;

%% Axial derivative

dthetadz = computeAxialDerivative(thetaOld,mesh.dz);

%% Solve every axial station

for j = 1:Nz

    r = mesh.r(:,j);

    [a,b,c] = assembleEnergyMatrix(r,par,prop);

    rhs = assembleEnergyRHS( ...
    thetaOld(:,j),...
    u(:,j),...
    v(:,j),...
    model.gradients,...
    j,...
    par,...
    prop);
    thetaColumn = tdma(a,b,c,rhs);

    %% Boundary conditions

    thetaColumn(1) = thetaColumn(2);

    thetaColumn(end) = 1;

    thetaNew(:,j) = thetaColumn;

end

%% Store

model.fields.theta = thetaNew;

%% Residual

model.history.temperatureResidual(end+1) = ...
    max(abs(thetaNew(:)-thetaOld(:)));

end