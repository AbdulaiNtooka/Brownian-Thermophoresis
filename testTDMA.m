clc
clear

% Tridiagonal system
A = [ 2 -1  0  0;
     -1  2 -1  0;
      0 -1  2 -1;
      0  0 -1  2];

d = [1;0;0;1];

% Extract diagonals
n = size(A,1);

a = zeros(n,1);
b = diag(A);
c = zeros(n,1);

a(2:n)   = diag(A,-1);
c(1:n-1) = diag(A,1);

% TDMA solution
x_tdma = tdma(a,b,c,d);

% MATLAB reference solution
x_matlab = A\d;

disp('TDMA Solution')
disp(x_tdma)

disp('MATLAB Solution')
disp(x_matlab)

fprintf('\nMaximum absolute error = %.3e\n', ...
        max(abs(x_tdma-x_matlab)));