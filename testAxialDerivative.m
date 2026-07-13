clear
clc

Nz = 100;

Nr = 20;

z = linspace(0,1,Nz);

dz = z(2)-z(1);

%% Test function

F = zeros(Nr,Nz);

for i = 1:Nr

    F(i,:) = z.^2;

end

%% Exact derivative

exact = 2*z;

%% Numerical derivative

num = computeAxialDerivative(F,dz);

error = max(abs(num(1,:)-exact));

fprintf('Maximum Error = %.3e\n',error);