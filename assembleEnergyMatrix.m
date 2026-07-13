function [a,b,c] = assembleEnergyMatrix(r,par,prop)
%==============================================================
% ASSEMBLEENERGYMATRIX
%
% Crank-Nicolson matrix for the energy equation.
%==============================================================

N = length(r);

a = zeros(N,1);
b = zeros(N,1);
c = zeros(N,1);

alpha = prop.k_hnf / ...
       (par.k_f*par.Re*par.Pr);

cpRatio = prop.cpRatio;

for i = 2:N-1

    dr = r(i+1)-r(i);

    ri = r(i);

    a(i) = -0.5*alpha * ...
        (1/dr^2 - 1/(2*ri*dr));

    b(i) = cpRatio/par.dt ...
         + alpha/dr^2;

    c(i) = -0.5*alpha * ...
        (1/dr^2 + 1/(2*ri*dr));

end

%% Centreline

b(1)=1;
c(1)=-1;

%% Wall

b(N)=1;

end