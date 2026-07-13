function L = laplacianR(f,r)
%==============================================================
% LAPLACIANR
%
% Computes
%
% d²f/dr² + (1/r)df/dr
%
%==============================================================

f = f(:);

r = r(:);

N = length(f);

L = zeros(N,1);

%% Interior nodes

for i = 2:N-1

    dr = r(i+1)-r(i);

    d1 = (f(i+1)-f(i-1))/(2*dr);

    d2 = (f(i+1)-2*f(i)+f(i-1))/dr^2;

    L(i)=d2+d1/r(i);

end

%% Centreline

dr = r(2)-r(1);

L(1)=4*(f(2)-f(1))/dr^2;

%% Wall

L(end)=L(end-1);

end