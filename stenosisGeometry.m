function geom = stenosisGeometry(par)
%==============================================================
% STENOSISGEOMETRY
%
% Generates cosine-shaped stenosed artery geometry.
%
% MATLAB R2024a
%==============================================================

%% Axial coordinate

z = linspace(0, par.L, par.Nz);

R = par.R0 * ones(size(z));

dRdz = zeros(size(z));

%% Stenosis limits

zStart = par.z0 - par.Ls/2;
zEnd   = par.z0 + par.Ls/2;

%% Geometry

for j = 1:length(z)

    if z(j) >= zStart && z(j) <= zEnd

        xi = 2*pi*(z(j)-par.z0)/par.Ls;

        R(j) = par.R0 ...
             - 0.5*par.delta*(1+cos(xi));

        dRdz(j) = ...
            par.delta*pi/par.Ls*sin(xi);

    end

end

%% Store structure

geom.z = z;

geom.R = R;

geom.dRdz = dRdz;

geom.zStart = zStart;

geom.zEnd = zEnd;

geom.minimumRadius = min(R);

geom.maximumRadius = max(R);

geom.stenosisSeverity = ...
    100*(par.delta/par.R0);

end