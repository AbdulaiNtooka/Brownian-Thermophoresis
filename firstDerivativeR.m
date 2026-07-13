function dfdR = firstDerivativeR(f,r)
%==============================================================
% FIRSTDERIVATIVER
%
% Computes the first derivative with respect to r
% using second-order central differences.
%
% INPUTS
%   f : Variable (Nr+1 x 1)
%   r : Radial coordinates
%
% OUTPUT
%   dfdR : df/dr
%==============================================================

f = f(:);
r = r(:);

N = length(f);

dfdR = zeros(N,1);

%% Interior nodes

for i = 2:N-1

    dr = r(i+1)-r(i);

    dfdR(i) = (f(i+1)-f(i-1))/(2*dr);

end

%% Centreline (symmetry)

dfdR(1) = 0;

%% Wall

dr = r(end)-r(end-1);

dfdR(end) = (f(end)-f(end-1))/dr;

end