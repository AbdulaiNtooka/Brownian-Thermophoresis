function prop = hybridProperties(par)
%=============================================================
% HYBRIDPROPERTIES
%
% Computes effective thermophysical properties of the
% Au-Fe3O4/Blood hybrid nanofluid.
%
% MATLAB R2024a
%=============================================================

%% Nanoparticle volume fractions

phi1 = par.phiAu;
phi2 = par.phiFe;

phi = phi1 + phi2;

%% ----------------------------------------------------------
% Pure blood limit
%-----------------------------------------------------------

if phi == 0

    prop.rho_hnf   = par.rho_f;

    prop.mu_hnf    = par.mu_f;

    prop.rhocp_hnf = par.rho_f*par.cp_f;

    prop.k_hnf     = par.k_f;

    prop.sigma_hnf = par.sigma_f;

    return

end

%% ----------------------------------------------------------
% Effective density
%-----------------------------------------------------------

prop.rho_hnf = ...
    (1-phi)*par.rho_f ...
    + phi1*par.rho_Au ...
    + phi2*par.rho_Fe;

%% ----------------------------------------------------------
% Effective heat capacity
%-----------------------------------------------------------

cpf  = par.rho_f*par.cp_f;

cpAu = par.rho_Au*par.cp_Au;

cpFe = par.rho_Fe*par.cp_Fe;

prop.rhocp_hnf = ...
    (1-phi)*cpf ...
    + phi1*cpAu ...
    + phi2*cpFe;

%% ----------------------------------------------------------
% Brinkman viscosity
%-----------------------------------------------------------

prop.mu_hnf = par.mu_f/(1-phi)^2.5;

%% ----------------------------------------------------------
% Maxwell thermal conductivity
%-----------------------------------------------------------

keff = (phi1*par.k_Au + phi2*par.k_Fe)/phi;

ratio = (keff + 2*par.k_f - 2*phi*(par.k_f-keff)) / ...
        (keff + 2*par.k_f + phi*(par.k_f-keff));

prop.k_hnf = par.k_f*ratio;

%% ----------------------------------------------------------
% Maxwell electrical conductivity
%-----------------------------------------------------------

sigmaEff = (phi1*par.sigma_Au + phi2*par.sigma_Fe)/phi;

R = sigmaEff/par.sigma_f;

prop.sigma_hnf = par.sigma_f*( ...
    1 + 3*phi*(R-1)/((R+2)-phi*(R-1)));

%% ----------------------------------------------------------
% Ratios used repeatedly by the solver
%-----------------------------------------------------------

prop.rhoRatio = prop.rho_hnf/par.rho_f;

prop.cpRatio = prop.rhocp_hnf/(par.rho_f*par.cp_f);

prop.kRatio = prop.k_hnf/par.k_f;

prop.sigmaRatio = prop.sigma_hnf/par.sigma_f;

end