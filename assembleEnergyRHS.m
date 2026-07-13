function rhs = assembleEnergyRHS( ...
            theta,...
            u,...
            v,...
            grad,...
            j,...
            par,...
            prop)
%==============================================================
% ASSEMBLEENERGYRHS
%
% RHS of the Crank-Nicolson Energy Equation
%
%==============================================================

N = length(theta);

rhs = zeros(N,1);

alpha = prop.k_hnf/(par.k_f*par.Re*par.Pr);

cpRatio = prop.cpRatio;

%% Read gradients

dthetadr = grad.temperature.dTdr(:,j);

dthetadz = grad.temperature.dTdz(:,j);

lapTheta = grad.temperature.laplacian(:,j);

dphidr = grad.concentration.dCdr(:,j);

dudr = grad.velocity.dudr(:,j);

%% Source

source = computeEnergySource( ...
            u,...
            v,...
            theta,...
            dthetadr,...
            dthetadz,...
            dphidr,...
            dudr,...
            par,...
            prop);

%% Assemble RHS

for i = 2:N-1

    rhs(i)= ...
          cpRatio*theta(i)/par.dt ...
        + 0.5*alpha*lapTheta(i) ...
        + source(i);

end

%% Boundary conditions

rhs(1)=0;
rhs(end)=1;

end