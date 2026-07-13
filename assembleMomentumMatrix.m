function [a,b,c] = assembleMomentumMatrix(r,par,prop)
%==============================================================
% ASSEMBLEMOMENTUMMATRIX
%
% Constructs the tridiagonal matrix coefficients for the
% Crank-Nicolson discretization of the momentum equation.
%
% Governing equation coefficients correspond to
% Equations (21)-(23) in the manuscript.
%
% INPUTS
%   r     - Radial coordinates at one axial station
%   par   - Parameter structure
%   prop  - Hybrid nanofluid properties
%
% OUTPUTS
%   a     - Lower diagonal
%   b     - Main diagonal
%   c     - Upper diagonal
%
% MATLAB R2024a
%==============================================================

N = length(r);

a = zeros(N,1);
b = zeros(N,1);
c = zeros(N,1);

%% Physical coefficients

alphaU = prop.muEff/(par.mu_f*par.Re);

rhoRatio   = prop.rhoRatio;
sigmaRatio = prop.sigmaRatio;

%% ----------------------------------------------------------
% Interior nodes
%% ----------------------------------------------------------

for i = 2:N-1

    dr = r(i+1)-r(i);
    ri = r(i);

    a(i) = -0.5*alphaU * ...
          (1/dr^2 - 1/(2*ri*dr));

    b(i) = rhoRatio/par.dt ...
         + alphaU/dr^2 ...
         + alphaU/(2*par.Da) ...
         + sigmaRatio*par.Ha^2/(2*par.Re);

    c(i) = -0.5*alphaU * ...
          (1/dr^2 + 1/(2*ri*dr));

end

%% ----------------------------------------------------------
% Centreline
%
% Symmetry:
%
% du/dr = 0
%
% Implement:
%
% u1 - u2 = 0
%% ----------------------------------------------------------

a(1) = 0.0;
b(1) = 1.0;
c(1) = -1.0;

%% ----------------------------------------------------------
% Wall
%
% No-slip:
%
% u = 0
%% ----------------------------------------------------------

a(N) = 0.0;
b(N) = 1.0;
c(N) = 0.0;

end