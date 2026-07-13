function S = computeConcentrationSource( ...
    u,...
    v,...
    phi,...
    dphidr,...
    dphidz)

%==============================================================
% COMPUTECONCENTRATIONSOURCE
%
% Explicit source term for the concentration equation.
%
% Current implementation:
%   ✓ Axial convection
%   ✓ Radial convection
%
%==============================================================

N = length(phi);

S = zeros(N,1);

for i = 2:N-1

    S(i) = ...
        -v(i)*dphidr(i) ...
        -u(i)*dphidz(i);

end

end