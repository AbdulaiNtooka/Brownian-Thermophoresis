function rhs = assembleConcentrationRHS( ...
            phi,...
            u,...
            v,...
            grad,...
            j,...
            par)
%==============================================================
% ASSEMBLECONCENTRATIONRHS
%
% RHS of the Crank-Nicolson Concentration Equation
%
%==============================================================

N = length(phi);

rhs = zeros(N,1);

alphaC = 1/(par.Re*par.Sc);

betaC = par.Nt/(par.Nb*par.Re*par.Sc);

%% Read gradients

dphidr = grad.concentration.dCdr(:,j);

dphidz = grad.concentration.dCdz(:,j);

lapPhi = grad.concentration.laplacian(:,j);

lapTheta = grad.temperature.laplacian(:,j);

%% Source

source = computeConcentrationSource( ...
            u,...
            v,...
            phi,...
            dphidr,...
            dphidz);

%% Assemble RHS

for i = 2:N-1

    rhs(i)= ...
          phi(i)/par.dt ...
        + 0.5*alphaC*lapPhi(i) ...
        + 0.5*betaC*lapTheta(i) ...
        - 0.5*par.Kr*phi(i) ...
        + source(i);

end

%% Boundary conditions

rhs(1)=0;
rhs(end)=1;

end