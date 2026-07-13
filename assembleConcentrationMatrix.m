function [a,b,c] = assembleConcentrationMatrix(r,par)
%==============================================================
% ASSEMBLECONCENTRATIONMATRIX
%
% Crank-Nicolson coefficient matrix for the
% nanoparticle concentration equation.
%
% Corresponds to Equations (32)-(34).
%
%==============================================================

N = length(r);

a = zeros(N,1);
b = zeros(N,1);
c = zeros(N,1);

alphaC = 1/(par.Re*par.Sc);

for i = 2:N-1

    dr = r(i+1)-r(i);
    ri = r(i);

    a(i) = -0.5*alphaC * ...
          (1/dr^2 - 1/(2*ri*dr));

    b(i) = 1/par.dt ...
         + alphaC/dr^2 ...
         + par.Kr/2;

    c(i) = -0.5*alphaC * ...
          (1/dr^2 + 1/(2*ri*dr));

end

%% Centreline

b(1) = 1;
c(1) = -1;

%% Wall

b(N) = 1;

end