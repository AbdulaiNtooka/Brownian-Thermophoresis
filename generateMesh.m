function mesh = generateMesh(par,geom)
%==============================================================
% GENERATEMESH
%
% Generates the physical (r,z) mesh for the stenosed artery.
%
% This implementation follows the manuscript exactly:
%
%   r_i = i*dr
%   dr = R(z)/Nr
%
% MATLAB R2024a
%==============================================================

Nr = par.Nr;
Nz = par.Nz;

z = geom.z;

Rmesh = zeros(Nr+1,Nz);
Zmesh = zeros(Nr+1,Nz);

dr = zeros(1,Nz);

for j = 1:Nz

    Rlocal = geom.R(j);

    dr(j) = Rlocal/Nr;

    r = linspace(0,Rlocal,Nr+1);

    Rmesh(:,j) = r(:);
    Zmesh(:,j) = z(j);

end

mesh.r = Rmesh;
mesh.z = Zmesh;

mesh.dr = dr;
mesh.dz = z(2)-z(1);

mesh.Nr = Nr;
mesh.Nz = Nz;

mesh.radius = geom.R;