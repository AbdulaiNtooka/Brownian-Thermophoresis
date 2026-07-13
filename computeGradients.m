function gradients = computeGradients(model)
%==============================================================
% COMPUTEGRADIENTS
%
% Computes all spatial derivatives required by the
% momentum, energy and concentration equations.
%
% MATLAB R2024a
%==============================================================

%% ----------------------------------------------------------
% Read fields
%% ----------------------------------------------------------

mesh = model.mesh;

u     = model.fields.u;
theta = model.fields.theta;
phi   = model.fields.phi;

Nr = mesh.Nr;
Nz = mesh.Nz;

%% ----------------------------------------------------------
% Allocate
%% ----------------------------------------------------------

gradients.dudr     = zeros(Nr+1,Nz);
gradients.dudz     = zeros(Nr+1,Nz);

gradients.dthetadr = zeros(Nr+1,Nz);
gradients.dthetadz = zeros(Nr+1,Nz);

gradients.dphidr   = zeros(Nr+1,Nz);
gradients.dphidz   = zeros(Nr+1,Nz);

gradients.lapU     = zeros(Nr+1,Nz);
gradients.lapTheta = zeros(Nr+1,Nz);
gradients.lapPhi   = zeros(Nr+1,Nz);

%% ----------------------------------------------------------
% Axial derivatives
%% ----------------------------------------------------------

gradients.dudz     = computeAxialDerivative(u,mesh.dz);
gradients.dthetadz = computeAxialDerivative(theta,mesh.dz);
gradients.dphidz   = computeAxialDerivative(phi,mesh.dz);

%% ----------------------------------------------------------
% Radial derivatives
%% ----------------------------------------------------------

for j = 1:Nz

    r = mesh.r(:,j);

    %% Interior

    for i = 2:Nr

        dr = r(i+1)-r(i);

        gradients.dudr(i,j) = ...
            (u(i+1,j)-u(i-1,j))/(2*dr);

        gradients.dthetadr(i,j) = ...
            (theta(i+1,j)-theta(i-1,j))/(2*dr);

        gradients.dphidr(i,j) = ...
            (phi(i+1,j)-phi(i-1,j))/(2*dr);

    end

    %% Centreline

    gradients.dudr(1,j)     = 0;
    gradients.dthetadr(1,j) = 0;
    gradients.dphidr(1,j)   = 0;

    %% Wall

    dr = r(end)-r(end-1);

    gradients.dudr(end,j) = ...
        (u(end,j)-u(end-1,j))/dr;

    gradients.dthetadr(end,j) = ...
        (theta(end,j)-theta(end-1,j))/dr;

    gradients.dphidr(end,j) = ...
        (phi(end,j)-phi(end-1,j))/dr;

end

%% ----------------------------------------------------------
% Radial Laplacians
%% ----------------------------------------------------------

for j = 1:Nz

    r = mesh.r(:,j);

    for i = 2:Nr

        dr = r(i+1)-r(i);

        gradients.lapU(i,j) = ...
            (u(i+1,j)-2*u(i,j)+u(i-1,j))/dr^2 ...
          + gradients.dudr(i,j)/r(i);

        gradients.lapTheta(i,j) = ...
            (theta(i+1,j)-2*theta(i,j)+theta(i-1,j))/dr^2 ...
          + gradients.dthetadr(i,j)/r(i);

        gradients.lapPhi(i,j) = ...
            (phi(i+1,j)-2*phi(i,j)+phi(i-1,j))/dr^2 ...
          + gradients.dphidr(i,j)/r(i);

    end

    %% Centreline (L'Hôpital)

    dr = r(2)-r(1);

    gradients.lapU(1,j) = ...
        4*(u(2,j)-u(1,j))/dr^2;

    gradients.lapTheta(1,j) = ...
        4*(theta(2,j)-theta(1,j))/dr^2;

    gradients.lapPhi(1,j) = ...
        4*(phi(2,j)-phi(1,j))/dr^2;

    %% Wall

    gradients.lapU(end,j)     = gradients.lapU(end-1,j);
    gradients.lapTheta(end,j) = gradients.lapTheta(end-1,j);
    gradients.lapPhi(end,j)   = gradients.lapPhi(end-1,j);

end

%% ----------------------------------------------------------
% Radial velocity from continuity
%% ----------------------------------------------------------

gradients.v = computeRadialVelocity(u,mesh);

%% ----------------------------------------------------------
% Convenience aliases
%% ----------------------------------------------------------

gradients.velocity.dudr       = gradients.dudr;
gradients.velocity.dudz       = gradients.dudz;
gradients.velocity.laplacian  = gradients.lapU;

gradients.temperature.dTdr       = gradients.dthetadr;
gradients.temperature.dTdz       = gradients.dthetadz;
gradients.temperature.laplacian  = gradients.lapTheta;

gradients.concentration.dCdr       = gradients.dphidr;
gradients.concentration.dCdz       = gradients.dphidz;
gradients.concentration.laplacian  = gradients.lapPhi;

end