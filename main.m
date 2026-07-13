%% ============================================================
% Blood-Based Au-Fe3O4 Hybrid Nanofluid Solver
%
% Full 2D Crank-Nicolson Finite Difference Solver
%
% MATLAB R2024a
%
% Main Driver
%==============================================================

clear;
clc;
close all;

fprintf('\n');
disp('========================================================');
disp(' Blood-Based Au-Fe3O4 Hybrid Nanofluid Solver');
disp(' Version 1.0');
disp('========================================================');

%% ============================================================
% Initialize Simulation
%==============================================================

model = initializeSimulation();

%% ============================================================
% Development Options
%==============================================================

% Keep pressure correction OFF during solver development.
% Enable only after full verification.
model.par.usePressureCorrection = false;

%% ============================================================
% Create Results Folder
%==============================================================

model.paths.results = fullfile(pwd,'Results');

if ~exist(model.paths.results,'dir')
    mkdir(model.paths.results);
end

%% ============================================================
% Display Simulation Summary
%==============================================================

fprintf('\n');
disp('---------------- Simulation Summary ----------------');

fprintf('Grid Size               : %d x %d\n', ...
    model.mesh.Nr+1,model.mesh.Nz);

fprintf('Time Step               : %.4e\n',model.par.dt);
fprintf('Final Time              : %.4f\n',model.par.tFinal);

fprintf('Reynolds Number         : %.2f\n',model.par.Re);
fprintf('Hartmann Number         : %.2f\n',model.par.Ha);
fprintf('Darcy Number            : %.2f\n',model.par.Da);
fprintf('Prandtl Number          : %.2f\n',model.par.Pr);
fprintf('Schmidt Number          : %.2f\n',model.par.Sc);
fprintf('Brownian Parameter      : %.2f\n',model.par.Nb);
fprintf('Thermophoretic Parameter: %.2f\n',model.par.Nt);
fprintf('Reaction Parameter      : %.2f\n',model.par.Kr);

fprintf('\n');

fprintf('Hybrid Density          : %.3f\n',model.prop.rho_hnf);
fprintf('Hybrid Viscosity        : %.6e\n',model.prop.mu_hnf);
fprintf('Casson Viscosity        : %.6e\n',model.prop.muEff);
fprintf('Thermal Conductivity    : %.6f\n',model.prop.k_hnf);
fprintf('Electrical Conductivity : %.6e\n',model.prop.sigma_hnf);

fprintf('\n');
disp('---------------- Solver Options ----------------');

fprintf('Development Mode        : %d\n',model.par.developmentMode);
fprintf('Pressure Correction     : %d\n',model.par.usePressureCorrection);
fprintf('Maximum Nonlinear Iter. : %d\n',model.par.maxNonlinearIterations);
fprintf('Tolerance               : %.1e\n',model.par.tol);

%% ============================================================
% Geometry
%==============================================================

figure('Name','Geometry','Color','w');

plot(model.geom.z,...
     model.geom.R,...
     'k','LineWidth',2);

xlabel('Axial Coordinate');
ylabel('Radius');

title('Cosine Stenosed Artery');

grid on;
box on;

try
    exportgraphics(gcf,...
        fullfile(model.paths.results,'Geometry.png'),...
        'Resolution',300);
catch
end

%% ============================================================
% Mesh
%==============================================================

figure('Name','Mesh','Color','w');

hold on

for j = 1:model.mesh.Nz
    plot(model.mesh.z(:,j),...
         model.mesh.r(:,j),'k');
end

for i = 1:model.mesh.Nr+1
    plot(model.mesh.z(i,:),...
         model.mesh.r(i,:),...
         'k');
end

xlabel('Axial Coordinate');
ylabel('Radial Coordinate');

title('Finite Difference Mesh');

axis equal
grid on
box on

try
    exportgraphics(gcf,...
        fullfile(model.paths.results,'Mesh.png'),...
        'Resolution',300);
catch
end

%% ============================================================
% Run Simulation
%==============================================================

fprintf('\n');
disp('========================================================');
disp('Starting Numerical Simulation');
disp('========================================================');

cpuTimer = tic;

model = timeMarching(model);

model.history.totalCPU = toc(cpuTimer);
fprintf('\n');
disp('---------------- Solution Statistics ----------------');

fprintf('Velocity     : Min = %.6e   Max = %.6e\n', ...
    min(model.fields.u(:)), max(model.fields.u(:)));

fprintf('Temperature  : Min = %.6e   Max = %.6e\n', ...
    min(model.fields.theta(:)), max(model.fields.theta(:)));

fprintf('Concentration: Min = %.6e   Max = %.6e\n', ...
    min(model.fields.phi(:)), max(model.fields.phi(:)));

%% ============================================================
% Solver Summary
%==============================================================

fprintf('\n');
disp('---------------- Solver Summary ----------------');

fprintf('CPU Time          : %.3f s\n', ...
    model.history.totalCPU);

fprintf('Final Time        : %.6f\n', ...
    model.time.current);

fprintf('Completed Steps   : %d\n', ...
    model.time.step);

fprintf('Converged         : %d\n', ...
    model.status.converged);

fprintf('Message           : %s\n', ...
    model.status.message);

if isfield(model.history,'residual') && ...
        ~isempty(model.history.residual)

    fprintf('Final Residual    : %.3e\n', ...
        model.history.residual(end));

end

%% ============================================================
% Convergence Plot
%==============================================================

if isfield(model.history,'residual') && ...
        ~isempty(model.history.residual)

    figure('Name','Convergence','Color','w');

    semilogy(model.history.residual,...
             '-o',...
             'LineWidth',2,...
             'MarkerSize',5);

    xlabel('Nonlinear Iteration');
    ylabel('Maximum Relative Residual');

    title('Nonlinear Convergence');

    grid on;
    box on;

    try
        exportgraphics(gcf,...
            fullfile(model.paths.results,...
            'NonlinearConvergence.png'),...
            'Resolution',300);
    catch
    end

end

%% ============================================================
% Post Processing
%==============================================================

if exist('postProcessing','file') == 2

    try

        model = postProcessing(model);

    catch ME

        fprintf('\n');
        disp('Post-processing failed.');

        fprintf('%s\n',ME.message);

    end

end

%% ============================================================
% Save Results
%==============================================================

save(fullfile(model.paths.results,...
    'SimulationResults.mat'),'model');

fprintf('\n');
disp('Simulation data saved successfully.');

%% ============================================================
% Finish
%==============================================================

fprintf('\n');
disp('========================================================');
disp('Simulation Completed');
disp('========================================================');

fprintf('Results Folder:\n%s\n',model.paths.results);

disp('Program Completed Successfully.');