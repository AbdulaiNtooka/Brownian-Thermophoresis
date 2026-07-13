function S = computeEnergySource( ...
            u,...
            v,...
            theta,...
            dthetadr,...
            dthetadz,...
            dphidr,...
            dudr,...
            par,...
            prop)
%==============================================================
% COMPUTEENERGYSOURCE
%
% Computes the explicit nonlinear source term in the
% energy equation.
%
% Corresponds to Equation (30) in the manuscript.
%
% MATLAB R2024a
%==============================================================

N = length(theta);

S = zeros(N,1);

%% Coefficients

alphaMu = prop.muEff/par.mu_f;

sigmaRatio = prop.sigmaRatio;

for i = 2:N-1

    %% ------------------------------------------
    % Convection
    %% ------------------------------------------

    convection = ...
        -v(i)*dthetadr(i) ...
        -u(i)*dthetadz(i);

    %% ------------------------------------------
    % Brownian motion
    %% ------------------------------------------

    brownian = ...
        (par.Nb/(par.Re*par.Pr)) ...
        * dphidr(i) * dthetadr(i);

    %% ------------------------------------------
    % Thermophoresis
    %% ------------------------------------------

    thermo = ...
        (par.Nt/(par.Re*par.Pr)) ...
        * dthetadr(i)^2;

    %% ------------------------------------------
    % Viscous dissipation
    %% ------------------------------------------

    viscous = ...
        (par.Ec/par.Re) ...
        * alphaMu ...
        * dudr(i)^2;

    %% ------------------------------------------
    % Joule heating
    %% ------------------------------------------

    joule = ...
        (par.Ec/par.Re) ...
        * sigmaRatio ...
        * par.Ha^2 ...
        * u(i)^2;

    %% ------------------------------------------
    % Total source
    %% ------------------------------------------

    S(i) = ...
        convection ...
      + brownian ...
      + thermo ...
      + viscous ...
      + joule;

end

end