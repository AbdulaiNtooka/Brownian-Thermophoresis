clear
clc

Nr = 100;

r = linspace(0,1,Nr+1)';

% Test function
f = r.^2;

% Exact derivatives
exact1 = 2*r;
exact2 = 2*ones(size(r));
exactLap = 4*ones(size(r));

% Numerical derivatives
num1 = firstDerivativeR(f,r);
num2 = secondDerivativeR(f,r);
numLap = laplacianR(f,r);

fprintf('Maximum error (1st derivative)  = %.3e\n', ...
    max(abs(num1-exact1)));

fprintf('Maximum error (2nd derivative)  = %.3e\n', ...
    max(abs(num2-exact2)));

fprintf('Maximum error (Laplacian)       = %.3e\n', ...
    max(abs(numLap-exactLap)));