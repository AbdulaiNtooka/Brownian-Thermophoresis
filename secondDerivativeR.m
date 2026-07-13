function d2fdR2 = secondDerivativeR(f,r)
%==============================================================
% SECONDDERIVATIVER
%
% Computes the second derivative with respect to r.
%==============================================================

f = f(:);
r = r(:);

N = length(f);

d2fdR2 = zeros(N,1);

%% Interior

for i = 2:N-1

    dr = r(i+1)-r(i);

    d2fdR2(i) = ...
        (f(i+1)-2*f(i)+f(i-1))/dr^2;

end

%% Centreline (L'Hopital)

dr = r(2)-r(1);

d2fdR2(1) = 4*(f(2)-f(1))/dr^2;

%% Wall

d2fdR2(end)=d2fdR2(end-1);

end