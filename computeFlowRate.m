function flow = computeFlowRate(u,mesh)
%==============================================================
% COMPUTEFLOWRATE
%
% Computes the volumetric flow rate
%
% Q = 2*pi*int(u*r*dr)
%
% using the physical radius stored in the mesh.
%==============================================================

Nr = mesh.Nr;
Nz = mesh.Nz;

Q = zeros(1,Nz);

for j = 1:Nz

    r = mesh.r(:,j);

    uj = u(:,j);

    integral = 0;

    for i = 1:Nr

        dr = r(i+1)-r(i);

        integral = integral + ...
            0.5*( ...
            uj(i)*r(i) + ...
            uj(i+1)*r(i+1) )*dr;

    end

    Q(j)=2*pi*integral;

end

flow.Qz = Q;

flow.Qmean = mean(Q);

flow.Qmax = max(Q);

flow.Qmin = min(Q);

end