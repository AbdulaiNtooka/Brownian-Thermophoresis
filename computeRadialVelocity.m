function v = computeRadialVelocity(u,mesh)
%==============================================================
% COMPUTERADIALVELOCITY
%
% Computes radial velocity from continuity
%
% MATLAB R2024a
%==============================================================

Nr = mesh.Nr;
Nz = mesh.Nz;

%% Physical radius

rMesh = mesh.r;

%% Axial derivative

dudz = computeAxialDerivative(u,mesh.dz);

%% Allocate

v = zeros(Nr+1,Nz);

for j = 1:Nz

    r = rMesh(:,j);

    %% Centreline

    v(1,j)=0;

    %% Interior

    for i=2:Nr+1

        integral=0;

        for k=1:i-1

            dr = r(k+1)-r(k);

            integral = integral + ...
                0.5*( ...
                r(k)*dudz(k,j)+ ...
                r(k+1)*dudz(k+1,j))*dr;

        end

        if r(i)>eps

            v(i,j)=-integral/r(i);

        else

            v(i,j)=0;

        end

    end

end

end