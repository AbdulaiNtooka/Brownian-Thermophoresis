function fields = initializeFields(mesh)
%==============================================================
% INITIALIZEFIELDS
%
% Initializes all dependent variables.
%==============================================================

Nr = mesh.Nr;
Nz = mesh.Nz;

fields.u     = zeros(Nr+1,Nz);
fields.v     = zeros(Nr+1,Nz);
fields.theta = zeros(Nr+1,Nz);
fields.phi   = zeros(Nr+1,Nz);
fields.p     = zeros(Nr+1,Nz);

end