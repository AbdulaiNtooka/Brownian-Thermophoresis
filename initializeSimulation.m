function model = initializeSimulation()
%==============================================================
% INITIALIZESIMULATION
%
% Initializes the complete CFD model.
%
% MATLAB R2024a
%==============================================================

%% Parameters

model.par = inputParameters();

%% Geometry

model.geom = stenosisGeometry(model.par);

%% Mesh

model.mesh = generateMesh(model.par,model.geom);

%% Thermophysical properties

model.prop = hybridProperties(model.par);

%% Casson viscosity

model.prop.muEff = cassonViscosity( ...
    model.prop.mu_hnf,...
    model.par.beta);

%% Solution fields

model.fields = initializeFields(model.mesh);

%% Pressure

model.pressure = initializePressure();

%% Time

model.time.current = 0;
model.time.step = 0;
model.time.final = model.par.tFinal;

%% Convergence history

model.history.time = [];
model.history.residual = [];
model.history.flowError = [];
model.history.cpu = [];


%% Solver Status

model.status.timeStep = 0;
model.status.nonlinearIteration = 0;
model.status.pressureIteration = 0;

model.status.converged = false;
model.status.message = "Initialized";

%% History

model.history.time = [];

model.history.velocityResidual = [];

model.history.temperatureResidual = [];

model.history.concentrationResidual = [];

model.history.flowError = [];

model.history.pressureGradient = [];

model.history.cpu = [];

%% ==========================================================
% Output Paths
%==========================================================

model.paths.results = fullfile(pwd,'Results');

if ~exist(model.paths.results,'dir')
    mkdir(model.paths.results);
end
end