function par = inputParameters()
%==============================================================
% INPUT PARAMETERS
%
% Blood-Based Au-Fe3O4 Hybrid Nanofluid Solver
% MATLAB R2024a
%==============================================================

%% -----------------------------
% Geometry
%------------------------------
par.R0    = 1.0;      % Healthy artery radius
par.L     = 10.0;     % Computational domain length
par.delta = 0.30;     % Maximum stenosis height
par.Ls    = 2.0;      % Stenosis length
par.z0    = 5.0;      % Stenosis centre

%% -----------------------------
% Computational Grid
%------------------------------
par.Nr = 150;
par.Nz = 200;

%% -----------------------------
% Time Integration
%------------------------------
par.dt     = 1.0e-4;
par.tFinal = 1.0;

%% -----------------------------
% Dimensionless Parameters
%------------------------------
par.Re   = 5.0;
par.Ha   = 2.0;
par.Da   = 0.10;
par.Pr   = 7.0;
par.Sc   = 1.0;
par.Ec   = 0.20;
par.Nb   = 0.30;
par.Nt   = 0.20;
par.Kr   = 0.20;
par.beta = 2.0;

%% -----------------------------
% Nanoparticle Volume Fractions
%------------------------------
par.phiAu = 0.01;
par.phiFe = 0.01;

%% -----------------------------
% Pressure Correction
%------------------------------
par.lambdaP = 0.01;

%% -----------------------------
% Blood Properties
%------------------------------
par.rho_f   = 1063.0;
par.cp_f    = 3594.0;
par.k_f     = 0.50;
par.sigma_f = 0.667;
par.mu_f    = 3.5e-3;

%% -----------------------------
% Gold (Au)
%------------------------------
par.rho_Au   = 19320.0;
par.cp_Au    = 129.0;
par.k_Au     = 317.0;
par.sigma_Au = 4.10e7;

%% -----------------------------
% Fe3O4
%------------------------------
par.rho_Fe   = 5180.0;
par.cp_Fe    = 670.0;
par.k_Fe     = 6.0;
par.sigma_Fe = 100.0;

%% -----------------------------
% Temperature Dependent Viscosity
%------------------------------
par.mu0    = 3.5e-3;
par.T0     = 310.0;
par.alphaT = 0.02;

%% -----------------------------
% Reference Temperature
%------------------------------
par.Twall = 310.0;

%% ==========================================================
% ITERATIVE SOLVER CONTROLS
%==========================================================

% Nonlinear convergence tolerance
par.tol = 1.0e-6;

% Small number to avoid division by zero
par.eps = 1.0e-12;

%----------------------------------------------------------
% Iteration limits
%----------------------------------------------------------

% Nonlinear iterations
par.maxNonlinearIterations = 15;

% Pressure iterations
par.maxPressureIterations = 20;

%----------------------------------------------------------
% Pressure correction
%----------------------------------------------------------

% Disable while developing
par.usePressureCorrection = false;

% Relaxation factor
par.lambdaP = 0.01;

%----------------------------------------------------------
% Development Mode
%----------------------------------------------------------

par.developmentMode = true;

% Run only one timestep while debugging
par.maxDevelopmentSteps = 1;

% Console output
par.verbose = false;

% Print every N iterations
par.displayFrequency = 5;

par.developmentMode = false;

par.dt = 1e-3;

par.tFinal = 0.5;

par.maxNonlinearIterations = 100;

par.tol = 1e-5;

par.usePressureCorrection = false;

par.verbose = false;