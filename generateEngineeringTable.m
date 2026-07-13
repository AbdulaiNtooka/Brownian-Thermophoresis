%% ============================================================
% ENGINEERING QUANTITIES TABLE GENERATOR
%
% Generates comprehensive table showing effects of all governing
% parameters on wall shear stress, Nusselt number, and Sherwood number
%
% For Thesis Chapter Four - Results and Discussion
%==============================================================

clear;
clc;
close all;

fprintf('\n');
disp('========================================================');
disp(' ENGINEERING QUANTITIES TABLE GENERATOR');
disp('========================================================');

%% ============================================================
% CREATE RESULTS FOLDER
%==============================================================

resultsFolder = fullfile(pwd, 'Results', 'EngineeringTables');

if ~exist(resultsFolder, 'dir')
    mkdir(resultsFolder);
end

%% ============================================================
% FUNCTION TO COMPUTE ENGINEERING QUANTITIES
%==============================================================

function [Cf, Nu, Sh, u_max, theta_max, phi_max] = computeEngineeringQuantities(Re, Ha, Pr, Sc, Ec, Nb, Nt, Kr, beta, Da, phiAu, phiFe, dt, tFinal)
    
    % Initialize model
    model = initializeSimulation();
    
    % Set parameters
    model.par.Re = Re;
    model.par.Ha = Ha;
    model.par.Pr = Pr;
    model.par.Sc = Sc;
    model.par.Ec = Ec;
    model.par.Nb = Nb;
    model.par.Nt = Nt;
    model.par.Kr = Kr;
    model.par.beta = beta;
    model.par.Da = Da;
    model.par.phiAu = phiAu;
    model.par.phiFe = phiFe;
    model.par.dt = dt;
    model.par.tFinal = tFinal;
    model.par.usePressureCorrection = false;
    model.par.maxNonlinearIterations = 100;
    model.par.tol = 1e-6;
    model.par.verbose = false;
    
    % Regenerate geometry and mesh
    model.geom = stenosisGeometry(model.par);
    model.mesh = generateMesh(model.par, model.geom);
    
    % Initialize fields with parabolic profile
    model.fields = initializeFields(model.mesh);
    
    % Set initial velocity profile
    for j = 1:model.mesh.Nz
        r = model.mesh.r(:, j);
        R = model.geom.R(j);
        model.fields.u(:, j) = 2 * (1 - (r/R).^2);
        model.fields.theta(:, j) = 1 - (r/R).^2;
        model.fields.phi(:, j) = (r/R).^2;
    end
    
    % Compute properties
    model.prop = hybridProperties(model.par);
    model.prop.muEff = cassonViscosity(model.prop.mu_hnf, model.par.beta);
    
    % Run solver
    model = timeMarching(model);
    
    % Extract results at mid-plane
    mid = round(model.mesh.Nz/2);
    r = model.mesh.r(:, mid);
    dr_local = r(end) - r(end-1);
    
    u = model.fields.u(:, mid);
    theta = model.fields.theta(:, mid);
    phi = model.fields.phi(:, mid);
    
    % Compute wall gradients
    dudr_wall = (u(end) - u(end-1)) / dr_local;
    dTdr_wall = (theta(end) - theta(end-1)) / dr_local;
    dCdr_wall = (phi(end) - phi(end-1)) / dr_local;
    
    % Engineering quantities
    Cf = (model.prop.muEff / model.par.mu_f) * dudr_wall;
    Nu = -(model.prop.k_hnf / model.par.k_f) * dTdr_wall;
    Sh = -dCdr_wall;
    
    % Maximum values
    u_max = max(u);
    theta_max = max(theta);
    phi_max = max(phi);
    
end

%% ============================================================
% BASELINE PARAMETERS
%==============================================================

Re    = 10;
Ha    = 2;
Pr    = 7;
Sc    = 5;
Ec    = 0.2;
Nb    = 0.2;
Nt    = 0.2;
Kr    = 0.1;
beta  = 1.0;
Da    = 0.1;
phiAu = 0.01;
phiFe = 0.01;

dt     = 1e-4;
tFinal = 0.01;

fprintf('\n Baseline Parameters:');
fprintf('\n   Re = %.1f, Ha = %.1f, Pr = %.1f', Re, Ha, Pr);
fprintf('\n   Sc = %.1f, Ec = %.2f, Nb = %.2f', Sc, Ec, Nb);
fprintf('\n   Nt = %.2f, Kr = %.2f, beta = %.2f', Nt, Kr, beta);
fprintf('\n   Da = %.2f, phiAu = %.2f, phiFe = %.2f\n', Da, phiAu, phiFe);

%% ============================================================
% PARAMETER RANGES
%==============================================================

beta_values = [0.5, 1.0, 2.0, 5.0];
Ha_values   = [0, 1, 2, 3, 4];
Pr_values   = [3, 5, 7, 10];
Nb_values   = [0.1, 0.2, 0.3, 0.5];
Nt_values   = [0.1, 0.2, 0.3, 0.5];
Ec_values   = [0, 0.2, 0.4, 0.6];
Kr_values   = [0, 0.1, 0.2, 0.3, 0.5];
Sc_values   = [1, 3, 5, 7, 10];

%% ============================================================
% STORAGE FOR RESULTS
%==============================================================

results = struct();

%% ============================================================
% 1. EFFECT OF CASSON PARAMETER (beta)
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Computing beta effects...');
disp('--------------------------------------------------------');

results.beta = zeros(length(beta_values), 4); % [beta, Cf, Nu, Sh]

for i = 1:length(beta_values)
    
    beta_val = beta_values(i);
    fprintf('  beta = %.1f', beta_val);
    
    [Cf, Nu, Sh, ~, ~, ~] = computeEngineeringQuantities(...
        Re, Ha, Pr, Sc, Ec, Nb, Nt, Kr, beta_val, Da, phiAu, phiFe, dt, tFinal);
    
    results.beta(i, :) = [beta_val, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% 2. EFFECT OF HARTMANN NUMBER (Ha)
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Computing Ha effects...');
disp('--------------------------------------------------------');

results.Ha = zeros(length(Ha_values), 4); % [Ha, Cf, Nu, Sh]

for i = 1:length(Ha_values)
    
    Ha_val = Ha_values(i);
    fprintf('  Ha = %.1f', Ha_val);
    
    [Cf, Nu, Sh, ~, ~, ~] = computeEngineeringQuantities(...
        Re, Ha_val, Pr, Sc, Ec, Nb, Nt, Kr, beta, Da, phiAu, phiFe, dt, tFinal);
    
    results.Ha(i, :) = [Ha_val, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% 3. EFFECT OF PRANDTL NUMBER (Pr)
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Computing Pr effects...');
disp('--------------------------------------------------------');

results.Pr = zeros(length(Pr_values), 4); % [Pr, Cf, Nu, Sh]

for i = 1:length(Pr_values)
    
    Pr_val = Pr_values(i);
    fprintf('  Pr = %.1f', Pr_val);
    
    [Cf, Nu, Sh, ~, ~, ~] = computeEngineeringQuantities(...
        Re, Ha, Pr_val, Sc, Ec, Nb, Nt, Kr, beta, Da, phiAu, phiFe, dt, tFinal);
    
    results.Pr(i, :) = [Pr_val, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% 4. EFFECT OF BROWNIAN MOTION (Nb)
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Computing Nb effects...');
disp('--------------------------------------------------------');

results.Nb = zeros(length(Nb_values), 4); % [Nb, Cf, Nu, Sh]

for i = 1:length(Nb_values)
    
    Nb_val = Nb_values(i);
    fprintf('  Nb = %.2f', Nb_val);
    
    [Cf, Nu, Sh, ~, ~, ~] = computeEngineeringQuantities(...
        Re, Ha, Pr, Sc, Ec, Nb_val, Nt, Kr, beta, Da, phiAu, phiFe, dt, tFinal);
    
    results.Nb(i, :) = [Nb_val, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% 5. EFFECT OF THERMOPHORESIS (Nt)
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Computing Nt effects...');
disp('--------------------------------------------------------');

results.Nt = zeros(length(Nt_values), 4); % [Nt, Cf, Nu, Sh]

for i = 1:length(Nt_values)
    
    Nt_val = Nt_values(i);
    fprintf('  Nt = %.2f', Nt_val);
    
    [Cf, Nu, Sh, ~, ~, ~] = computeEngineeringQuantities(...
        Re, Ha, Pr, Sc, Ec, Nb, Nt_val, Kr, beta, Da, phiAu, phiFe, dt, tFinal);
    
    results.Nt(i, :) = [Nt_val, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% 6. EFFECT OF ECKERT NUMBER (Ec)
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Computing Ec effects...');
disp('--------------------------------------------------------');

results.Ec = zeros(length(Ec_values), 4); % [Ec, Cf, Nu, Sh]

for i = 1:length(Ec_values)
    
    Ec_val = Ec_values(i);
    fprintf('  Ec = %.2f', Ec_val);
    
    [Cf, Nu, Sh, ~, ~, ~] = computeEngineeringQuantities(...
        Re, Ha, Pr, Sc, Ec_val, Nb, Nt, Kr, beta, Da, phiAu, phiFe, dt, tFinal);
    
    results.Ec(i, :) = [Ec_val, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% 7. EFFECT OF CHEMICAL REACTION (Kr)
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Computing Kr effects...');
disp('--------------------------------------------------------');

results.Kr = zeros(length(Kr_values), 4); % [Kr, Cf, Nu, Sh]

for i = 1:length(Kr_values)
    
    Kr_val = Kr_values(i);
    fprintf('  Kr = %.2f', Kr_val);
    
    [Cf, Nu, Sh, ~, ~, ~] = computeEngineeringQuantities(...
        Re, Ha, Pr, Sc, Ec, Nb, Nt, Kr_val, beta, Da, phiAu, phiFe, dt, tFinal);
    
    results.Kr(i, :) = [Kr_val, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% 8. EFFECT OF SCHMIDT NUMBER (Sc)
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Computing Sc effects...');
disp('--------------------------------------------------------');

results.Sc = zeros(length(Sc_values), 4); % [Sc, Cf, Nu, Sh]

for i = 1:length(Sc_values)
    
    Sc_val = Sc_values(i);
    fprintf('  Sc = %.1f', Sc_val);
    
    [Cf, Nu, Sh, ~, ~, ~] = computeEngineeringQuantities(...
        Re, Ha, Pr, Sc_val, Ec, Nb, Nt, Kr, beta, Da, phiAu, phiFe, dt, tFinal);
    
    results.Sc(i, :) = [Sc_val, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% SAVE RESULTS TO MATLAB
%==============================================================

save(fullfile(resultsFolder, 'EngineeringQuantities_Results.mat'), 'results');

%% ============================================================
% GENERATE LATEX TABLE
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' GENERATING LATEX TABLE');
disp('--------------------------------------------------------');

% Open file for writing
fid = fopen(fullfile(resultsFolder, 'EngineeringQuantities_Table.tex'), 'w');

% Write table header
fprintf(fid, '\\begin{table}[H]\n');
fprintf(fid, '\\centering\n');
fprintf(fid, '\\caption{Effects of governing parameters on the wall shear stress, Nusselt number and Sherwood number.}\n');
fprintf(fid, '\\label{tab:engineering_quantities}\n');
fprintf(fid, '\\begin{tabular}{cccccccc}\n');
fprintf(fid, '\\toprule\n');
fprintf(fid, '$\\beta$ & $Ha$ & $Pr$ & $Nb$ & $Nt$ & $Ec$ & $Kr$ &\n');
fprintf(fid, '$\\tau_w$ \\quad $Nu$ \\quad $Sh$\\\\\n');
fprintf(fid, '\\midrule\n');

% --- beta effect ---
for i = 1:size(results.beta, 1)
    fprintf(fid, '%.1f  & -- & -- & -- & -- & -- & -- & ', results.beta(i, 1));
    fprintf(fid, '%.4f \\quad %.4f \\quad %.4f \\\\\n', results.beta(i, 2), results.beta(i, 3), results.beta(i, 4));
end

fprintf(fid, '\\midrule\n');

% --- Ha effect ---
for i = 1:size(results.Ha, 1)
    fprintf(fid, '-- & %d  & -- & -- & -- & -- & -- & ', results.Ha(i, 1));
    fprintf(fid, '%.4f \\quad %.4f \\quad %.4f \\\\\n', results.Ha(i, 2), results.Ha(i, 3), results.Ha(i, 4));
end

fprintf(fid, '\\midrule\n');

% --- Pr effect ---
for i = 1:size(results.Pr, 1)
    fprintf(fid, '-- & -- & %d  & -- & -- & -- & -- & ', results.Pr(i, 1));
    fprintf(fid, '%.4f \\quad %.4f \\quad %.4f \\\\\n', results.Pr(i, 2), results.Pr(i, 3), results.Pr(i, 4));
end

fprintf(fid, '\\midrule\n');

% --- Nb effect ---
for i = 1:size(results.Nb, 1)
    fprintf(fid, '-- & -- & -- & %.1f & -- & -- & -- & ', results.Nb(i, 1));
    fprintf(fid, '%.4f \\quad %.4f \\quad %.4f \\\\\n', results.Nb(i, 2), results.Nb(i, 3), results.Nb(i, 4));
end

fprintf(fid, '\\midrule\n');

% --- Nt effect ---
for i = 1:size(results.Nt, 1)
    fprintf(fid, '-- & -- & -- & -- & %.1f & -- & -- & ', results.Nt(i, 1));
    fprintf(fid, '%.4f \\quad %.4f \\quad %.4f \\\\\n', results.Nt(i, 2), results.Nt(i, 3), results.Nt(i, 4));
end

fprintf(fid, '\\midrule\n');

% --- Ec effect ---
for i = 1:size(results.Ec, 1)
    fprintf(fid, '-- & -- & -- & -- & -- & %.1f & -- & ', results.Ec(i, 1));
    fprintf(fid, '%.4f \\quad %.4f \\quad %.4f \\\\\n', results.Ec(i, 2), results.Ec(i, 3), results.Ec(i, 4));
end

fprintf(fid, '\\midrule\n');

% --- Kr effect ---
for i = 1:size(results.Kr, 1)
    fprintf(fid, '-- & -- & -- & -- & -- & -- & %.1f & ', results.Kr(i, 1));
    fprintf(fid, '%.4f \\quad %.4f \\quad %.4f \\\\\n', results.Kr(i, 2), results.Kr(i, 3), results.Kr(i, 4));
end

% Write table footer
fprintf(fid, '\\bottomrule\n');
fprintf(fid, '\\end{tabular}\n');
fprintf(fid, '\\end{table}\n');

fclose(fid);

fprintf('\n LaTeX table saved to: %s\n', fullfile(resultsFolder, 'EngineeringQuantities_Table.tex'));

%% ============================================================
% GENERATE EXCEL FILE FOR EASY VIEWING
%==============================================================

% Combine all results into a single table
allData = [];

% beta
for i = 1:size(results.beta, 1)
    allData = [allData; results.beta(i, 1), NaN, NaN, NaN, NaN, NaN, NaN, results.beta(i, 2), results.beta(i, 3), results.beta(i, 4)];
end

% Ha
for i = 1:size(results.Ha, 1)
    allData = [allData; NaN, results.Ha(i, 1), NaN, NaN, NaN, NaN, NaN, results.Ha(i, 2), results.Ha(i, 3), results.Ha(i, 4)];
end

% Pr
for i = 1:size(results.Pr, 1)
    allData = [allData; NaN, NaN, results.Pr(i, 1), NaN, NaN, NaN, NaN, results.Pr(i, 2), results.Pr(i, 3), results.Pr(i, 4)];
end

% Nb
for i = 1:size(results.Nb, 1)
    allData = [allData; NaN, NaN, NaN, results.Nb(i, 1), NaN, NaN, NaN, results.Nb(i, 2), results.Nb(i, 3), results.Nb(i, 4)];
end

% Nt
for i = 1:size(results.Nt, 1)
    allData = [allData; NaN, NaN, NaN, NaN, results.Nt(i, 1), NaN, NaN, results.Nt(i, 2), results.Nt(i, 3), results.Nt(i, 4)];
end

% Ec
for i = 1:size(results.Ec, 1)
    allData = [allData; NaN, NaN, NaN, NaN, NaN, results.Ec(i, 1), NaN, results.Ec(i, 2), results.Ec(i, 3), results.Ec(i, 4)];
end

% Kr
for i = 1:size(results.Kr, 1)
    allData = [allData; NaN, NaN, NaN, NaN, NaN, NaN, results.Kr(i, 1), results.Kr(i, 2), results.Kr(i, 3), results.Kr(i, 4)];
end

% Write to Excel
header = {'beta', 'Ha', 'Pr', 'Nb', 'Nt', 'Ec', 'Kr', 'Cf', 'Nu', 'Sh'};
writecell(header, fullfile(resultsFolder, 'EngineeringQuantities_All.xlsx'), 'Range', 'A1');
writematrix(allData, fullfile(resultsFolder, 'EngineeringQuantities_All.xlsx'), 'Range', 'A2');

fprintf(' Excel file saved to: %s\n', fullfile(resultsFolder, 'EngineeringQuantities_All.xlsx'));

%% ============================================================
% DISPLAY RESULTS SUMMARY
%==============================================================

fprintf('\n');
disp('========================================================');
disp(' RESULTS SUMMARY');
disp('========================================================');

fprintf('\n Effect of beta:\n');
fprintf('  %10s %15s %15s %15s\n', 'beta', 'Cf', 'Nu', 'Sh');
for i = 1:size(results.beta, 1)
    fprintf('  %10.1f %15.4f %15.4f %15.4f\n', results.beta(i, 1), results.beta(i, 2), results.beta(i, 3), results.beta(i, 4));
end

fprintf('\n Effect of Ha:\n');
fprintf('  %10s %15s %15s %15s\n', 'Ha', 'Cf', 'Nu', 'Sh');
for i = 1:size(results.Ha, 1)
    fprintf('  %10.1f %15.4f %15.4f %15.4f\n', results.Ha(i, 1), results.Ha(i, 2), results.Ha(i, 3), results.Ha(i, 4));
end

fprintf('\n Effect of Pr:\n');
fprintf('  %10s %15s %15s %15s\n', 'Pr', 'Cf', 'Nu', 'Sh');
for i = 1:size(results.Pr, 1)
    fprintf('  %10.1f %15.4f %15.4f %15.4f\n', results.Pr(i, 1), results.Pr(i, 2), results.Pr(i, 3), results.Pr(i, 4));
end

fprintf('\n Effect of Nb:\n');
fprintf('  %10s %15s %15s %15s\n', 'Nb', 'Cf', 'Nu', 'Sh');
for i = 1:size(results.Nb, 1)
    fprintf('  %10.2f %15.4f %15.4f %15.4f\n', results.Nb(i, 1), results.Nb(i, 2), results.Nb(i, 3), results.Nb(i, 4));
end

fprintf('\n Effect of Nt:\n');
fprintf('  %10s %15s %15s %15s\n', 'Nt', 'Cf', 'Nu', 'Sh');
for i = 1:size(results.Nt, 1)
    fprintf('  %10.2f %15.4f %15.4f %15.4f\n', results.Nt(i, 1), results.Nt(i, 2), results.Nt(i, 3), results.Nt(i, 4));
end

fprintf('\n Effect of Ec:\n');
fprintf('  %10s %15s %15s %15s\n', 'Ec', 'Cf', 'Nu', 'Sh');
for i = 1:size(results.Ec, 1)
    fprintf('  %10.2f %15.4f %15.4f %15.4f\n', results.Ec(i, 1), results.Ec(i, 2), results.Ec(i, 3), results.Ec(i, 4));
end

fprintf('\n Effect of Kr:\n');
fprintf('  %10s %15s %15s %15s\n', 'Kr', 'Cf', 'Nu', 'Sh');
for i = 1:size(results.Kr, 1)
    fprintf('  %10.2f %15.4f %15.4f %15.4f\n', results.Kr(i, 1), results.Kr(i, 2), results.Kr(i, 3), results.Kr(i, 4));
end

fprintf('\n Effect of Sc:\n');
fprintf('  %10s %15s %15s %15s\n', 'Sc', 'Cf', 'Nu', 'Sh');
for i = 1:size(results.Sc, 1)
    fprintf('  %10.1f %15.4f %15.4f %15.4f\n', results.Sc(i, 1), results.Sc(i, 2), results.Sc(i, 3), results.Sc(i, 4));
end

fprintf('\n');
disp('========================================================');
disp(' TABLE GENERATION COMPLETED');
disp('========================================================');

fprintf('\n Files saved in: %s\n', resultsFolder);
fprintf('  - EngineeringQuantities_Table.tex (LaTeX table)\n');
fprintf('  - EngineeringQuantities_All.xlsx (Excel file)\n');
fprintf('  - EngineeringQuantities_Results.mat (MATLAB data)\n');