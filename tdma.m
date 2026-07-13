function x = tdma(a,b,c,d)
%==============================================================
% TDMA  Thomas Algorithm (Tri-Diagonal Matrix Algorithm)
%
% Solves the tridiagonal linear system
%
%   a(i)x(i-1) + b(i)x(i) + c(i)x(i+1) = d(i)
%
% INPUTS
%   a : Lower diagonal (n x 1)
%   b : Main diagonal  (n x 1)
%   c : Upper diagonal (n x 1)
%   d : Right-hand side (n x 1)
%
% OUTPUT
%   x : Solution vector
%
% MATLAB R2024a
%==============================================================

% Ensure column vectors
a = a(:);
b = b(:);
c = c(:);
d = d(:);

n = length(b);

% Basic consistency checks
if length(a) ~= n || length(c) ~= n || length(d) ~= n
    error('TDMA: All input vectors must have the same length.');
end

% Preallocate
P = zeros(n,1);
Q = zeros(n,1);
x = zeros(n,1);

% Check first pivot
if abs(b(1)) < eps
    error('TDMA: Zero pivot encountered at row 1.');
end

% Forward sweep
P(1) = c(1)/b(1);
Q(1) = d(1)/b(1);

for i = 2:n

    denom = b(i) - a(i)*P(i-1);

    if abs(denom) < eps
        error('TDMA: Zero pivot encountered at row %d.',i);
    end

    P(i) = c(i)/denom;
    Q(i) = (d(i)-a(i)*Q(i-1))/denom;

end

% Back substitution
x(n) = Q(n);

for i = n-1:-1:1
    x(i) = Q(i) - P(i)*x(i+1);
end

end