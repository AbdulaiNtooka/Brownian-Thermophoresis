function model = solveConcentration(model)
%==============================================================
% SOLVECONCENTRATION
%
% Crank-Nicolson TDMA solver for the nanoparticle
% concentration equation.
%
% Corresponds to Equation (31) of the manuscript.
%
% MATLAB R2024a
%==============================================================

%% ----------------------------------------------------------
% Short names
%% ----------------------------------------------------------

par  = model.par;
mesh = model.mesh;

phiOld = model.fields.phi;
phiNew = phiOld;

theta = model.fields.theta;
u      = model.fields.u;
v      = model.fields.v;

Nz = mesh.Nz;

%% ----------------------------------------------------------
% Axial derivative
%% ----------------------------------------------------------

dphidz = computeAxialDerivative(phiOld,mesh.dz);

%% ----------------------------------------------------------
% Solve each axial station
%% ----------------------------------------------------------

for j = 1:Nz

    r = mesh.r(:,j);

    %% Matrix

    [a,b,c] = assembleConcentrationMatrix(r,par);

    %% RHS

    rhs = assembleConcentrationRHS( ...
    phiOld(:,j),...
    u(:,j),...
    v(:,j),...
    model.gradients,...
    j,...
    par);

    %% TDMA

    phiColumn = tdma(a,b,c,rhs);

    %% ------------------------------------------------------
    % Boundary conditions
    %% ------------------------------------------------------

    % Centreline symmetry

    phiColumn(1) = phiColumn(2);

    % Wall concentration

    phiColumn(end) = 1.0;

    %% Store

    phiNew(:,j) = phiColumn;

end

%% ----------------------------------------------------------
% Update field
%% ----------------------------------------------------------

model.fields.phi = phiNew;

%% ----------------------------------------------------------
% Concentration residual
%% ----------------------------------------------------------

model.history.concentrationResidual(end+1) = ...
    max(abs(phiNew(:)-phiOld(:)));

end