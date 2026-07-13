function dfdz = computeAxialDerivative(f,dz)
%==============================================================
% COMPUTEAXIALDERIVATIVE
%
% Computes df/dz using second-order finite differences.
%
% Interior : Central Difference
% Inlet    : Forward Difference
% Outlet   : Backward Difference
%
% MATLAB R2024a
%==============================================================

[nr,nz] = size(f);

dfdz = zeros(nr,nz);

%% ----------------------------------------------------------
% Interior nodes
%% ----------------------------------------------------------

for j = 2:nz-1

    dfdz(:,j) = ...
        (f(:,j+1)-f(:,j-1))/(2*dz);

end

%% ----------------------------------------------------------
% Inlet (Second-order Forward)
%% ----------------------------------------------------------

dfdz(:,1) = ...
(-3*f(:,1)+4*f(:,2)-f(:,3))/(2*dz);

%% ----------------------------------------------------------
% Outlet (Second-order Backward)
%% ----------------------------------------------------------

dfdz(:,nz) = ...
(3*f(:,nz)-4*f(:,nz-1)+f(:,nz-2))/(2*dz);

end