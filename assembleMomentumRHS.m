function rhs = assembleMomentumRHS( ...
            u,...
            v,...
            grad,...
            j,...
            dpdz,...
            par,...
            prop)
%==============================================================
% ASSEMBLEMOMENTUMRHS
%
% RHS of the Crank-Nicolson Momentum Equation
%
% Equation (24)
%
%==============================================================
%----------------------------------------------------------
% Pressure sign convention
%
% dpdz is the driving pressure gradient (-dp/dz).
% Therefore it enters the RHS with a positive sign.
%----------------------------------------------------------
N = length(u);

rhs = zeros(N,1);

alphaU = prop.muEff/(par.mu_f*par.Re);

rhoRatio   = prop.rhoRatio;
sigmaRatio = prop.sigmaRatio;

%% Read gradients

dudr = grad.velocity.dudr(:,j);

dudz = grad.velocity.dudz(:,j);

lapU = grad.velocity.laplacian(:,j);

%% Assemble RHS

for i = 2:N-1

    convection = ...
        v(i)*dudr(i) ...
      + u(i)*dudz(i);

    rhs(i) = ...
      rhoRatio*u(i)/par.dt ...
    + 0.5*alphaU*lapU(i) ...
    - alphaU*u(i)/(2*par.Da) ...
    - sigmaRatio*par.Ha^2*u(i)/(2*par.Re) ...
    + dpdz ...
    - convection;

end

%% Boundary conditions

rhs(1)   = 0;
rhs(end) = 0;

end