%% ============================================================
% COMPREHENSIVE PARAMETER IMPACT STUDY
% 
% Generates figures showing the effect of major parameters on
% engineering quantities:
%   - Skin Friction Coefficient (Cf)
%   - Nusselt Number (Nu) 
%   - Sherwood Number (Sh)
%
% For Thesis Chapter Four
%==============================================================

clear;
clc;
close all;

fprintf('\n');
disp('========================================================');
disp(' Parameter Impact Study on Engineering Quantities');
disp('========================================================');

%% ============================================================
% Fixed Parameters (Baseline)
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

mu_f  = 1;
k_f   = 1;

Nr = 150;
R  = 1;
dr = R/Nr;

%% ============================================================
% Parameter Ranges for Study
%==============================================================

Ha_values    = [0, 1, 2, 3, 4];
Ec_values    = [0, 0.2, 0.4, 0.6, 0.8];
Kr_values    = [0, 0.1, 0.2, 0.3, 0.4];
Nb_values    = [0.1, 0.2, 0.3, 0.4, 0.5];
Nt_values    = [0.1, 0.2, 0.3, 0.4, 0.5];
Pr_values    = [3, 5, 7, 9, 11];
Beta_values  = [0.5, 1, 2, 3, 5];
Sc_values    = [1, 3, 5, 7, 10];
Re_values    = [5, 10, 15, 20, 25];

%% ============================================================
% Storage Structures
%==============================================================

results.Ha   = [];
results.Ec   = [];
results.Kr   = [];
results.Nb   = [];
results.Nt   = [];
results.Pr   = [];
results.Beta = [];
results.Sc   = [];
results.Re   = [];

%% ============================================================
% FUNCTION TO RUN SOLVER AND COMPUTE ENGINEERING QUANTITIES
%==============================================================

function [Cf, Nu, Sh] = computeEngineeringQuantities(Re, Ha, Pr, Sc, Ec, Nb, Nt, Kr, beta, Da, Nr, R, mu_f, k_f)
    
    %----------------------------------------------------------
    % Setup simulation
    %----------------------------------------------------------
    model = initializeSimulation();
    
    % Modify parameters
    model.par.Re   = Re;
    model.par.Ha   = Ha;
    model.par.Pr   = Pr;
    model.par.Sc   = Sc;
    model.par.Ec   = Ec;
    model.par.Nb   = Nb;
    model.par.Nt   = Nt;
    model.par.Kr   = Kr;
    model.par.beta = beta;
    model.par.Da   = Da;
    model.par.Nr   = Nr;
    
    % Regenerate geometry and mesh
    model.geom = stenosisGeometry(model.par);
    model.mesh = generateMesh(model.par, model.geom);
    model.fields = initializeFields(model.mesh);
    
    % Recompute properties
    model.prop = hybridProperties(model.par);
    model.prop.muEff = cassonViscosity(model.prop.mu_hnf, model.par.beta);
    
    % Disable pressure correction
    model.par.usePressureCorrection = false;
    
    %----------------------------------------------------------
    % Run solver
    %----------------------------------------------------------
    model = timeMarching(model);
    
    %----------------------------------------------------------
    % Compute engineering quantities at wall
    %----------------------------------------------------------
    u     = model.fields.u;
    theta = model.fields.theta;
    phi   = model.fields.phi;
    
    % Get radial grid at mid-plane
    mid = round(model.mesh.Nz/2);
    r = model.mesh.r(:, mid);
    dr_local = r(end) - r(end-1);
    
    % Wall gradients
    dudr_wall = (u(end, mid) - u(end-1, mid)) / dr_local;
    dTdr_wall = (theta(end, mid) - theta(end-1, mid)) / dr_local;
    dCdr_wall = (phi(end, mid) - phi(end-1, mid)) / dr_local;
    
    % Engineering quantities
    Cf = (model.prop.muEff / mu_f) * dudr_wall;
    Nu = -(model.prop.k_hnf / k_f) * dTdr_wall;
    Sh = -dCdr_wall;
    
end

%% ============================================================
% 1. HARTMANN NUMBER EFFECT
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Running Hartmann Number Study...');
disp('--------------------------------------------------------');

for i = 1:length(Ha_values)
    
    Ha = Ha_values(i);
    
    fprintf('  Ha = %.1f', Ha);
    
    [Cf, Nu, Sh] = computeEngineeringQuantities(...
        Re, Ha, Pr, Sc, Ec, Nb, Nt, Kr, beta, Da, Nr, R, mu_f, k_f);
    
    results.Ha = [results.Ha; Ha, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% 2. ECKERT NUMBER EFFECT
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Running Eckert Number Study...');
disp('--------------------------------------------------------');

for i = 1:length(Ec_values)
    
    Ec = Ec_values(i);
    
    fprintf('  Ec = %.2f', Ec);
    
    [Cf, Nu, Sh] = computeEngineeringQuantities(...
        Re, Ha, Pr, Sc, Ec, Nb, Nt, Kr, beta, Da, Nr, R, mu_f, k_f);
    
    results.Ec = [results.Ec; Ec, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% 3. CHEMICAL REACTION PARAMETER EFFECT
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Running Chemical Reaction Study...');
disp('--------------------------------------------------------');

for i = 1:length(Kr_values)
    
    Kr = Kr_values(i);
    
    fprintf('  Kr = %.2f', Kr);
    
    [Cf, Nu, Sh] = computeEngineeringQuantities(...
        Re, Ha, Pr, Sc, Ec, Nb, Nt, Kr, beta, Da, Nr, R, mu_f, k_f);
    
    results.Kr = [results.Kr; Kr, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% 4. BROWNIAN MOTION PARAMETER EFFECT
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Running Brownian Motion Study...');
disp('--------------------------------------------------------');

for i = 1:length(Nb_values)
    
    Nb = Nb_values(i);
    
    fprintf('  Nb = %.2f', Nb);
    
    [Cf, Nu, Sh] = computeEngineeringQuantities(...
        Re, Ha, Pr, Sc, Ec, Nb, Nt, Kr, beta, Da, Nr, R, mu_f, k_f);
    
    results.Nb = [results.Nb; Nb, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% 5. THERMOPHORESIS PARAMETER EFFECT
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Running Thermophoresis Study...');
disp('--------------------------------------------------------');

for i = 1:length(Nt_values)
    
    Nt = Nt_values(i);
    
    fprintf('  Nt = %.2f', Nt);
    
    [Cf, Nu, Sh] = computeEngineeringQuantities(...
        Re, Ha, Pr, Sc, Ec, Nb, Nt, Kr, beta, Da, Nr, R, mu_f, k_f);
    
    results.Nt = [results.Nt; Nt, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% 6. PRANDTL NUMBER EFFECT
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Running Prandtl Number Study...');
disp('--------------------------------------------------------');

for i = 1:length(Pr_values)
    
    Pr = Pr_values(i);
    
    fprintf('  Pr = %.2f', Pr);
    
    [Cf, Nu, Sh] = computeEngineeringQuantities(...
        Re, Ha, Pr, Sc, Ec, Nb, Nt, Kr, beta, Da, Nr, R, mu_f, k_f);
    
    results.Pr = [results.Pr; Pr, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% 7. CASSON PARAMETER EFFECT
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Running Casson Parameter Study...');
disp('--------------------------------------------------------');

for i = 1:length(Beta_values)
    
    beta = Beta_values(i);
    
    fprintf('  beta = %.2f', beta);
    
    [Cf, Nu, Sh] = computeEngineeringQuantities(...
        Re, Ha, Pr, Sc, Ec, Nb, Nt, Kr, beta, Da, Nr, R, mu_f, k_f);
    
    results.Beta = [results.Beta; beta, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% 8. SCHMIDT NUMBER EFFECT
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Running Schmidt Number Study...');
disp('--------------------------------------------------------');

for i = 1:length(Sc_values)
    
    Sc = Sc_values(i);
    
    fprintf('  Sc = %.2f', Sc);
    
    [Cf, Nu, Sh] = computeEngineeringQuantities(...
        Re, Ha, Pr, Sc, Ec, Nb, Nt, Kr, beta, Da, Nr, R, mu_f, k_f);
    
    results.Sc = [results.Sc; Sc, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% 9. REYNOLDS NUMBER EFFECT
%==============================================================

fprintf('\n');
disp('--------------------------------------------------------');
disp(' Running Reynolds Number Study...');
disp('--------------------------------------------------------');

for i = 1:length(Re_values)
    
    Re = Re_values(i);
    
    fprintf('  Re = %.2f', Re);
    
    [Cf, Nu, Sh] = computeEngineeringQuantities(...
        Re, Ha, Pr, Sc, Ec, Nb, Nt, Kr, beta, Da, Nr, R, mu_f, k_f);
    
    results.Re = [results.Re; Re, Cf, Nu, Sh];
    
    fprintf('  Cf = %.4f, Nu = %.4f, Sh = %.4f\n', Cf, Nu, Sh);
    
end

%% ============================================================
% DISPLAY RESULTS TABLES
%==============================================================

fprintf('\n');
disp('========================================================');
disp(' SUMMARY OF RESULTS');
disp('========================================================');

disp(' ');
disp('--- Hartmann Number (Ha) ---');
disp(array2table(results.Ha, ...
    'VariableNames', {'Ha', 'Cf', 'Nu', 'Sh'}));

disp(' ');
disp('--- Eckert Number (Ec) ---');
disp(array2table(results.Ec, ...
    'VariableNames', {'Ec', 'Cf', 'Nu', 'Sh'}));

disp(' ');
disp('--- Chemical Reaction (Kr) ---');
disp(array2table(results.Kr, ...
    'VariableNames', {'Kr', 'Cf', 'Nu', 'Sh'}));

disp(' ');
disp('--- Brownian Motion (Nb) ---');
disp(array2table(results.Nb, ...
    'VariableNames', {'Nb', 'Cf', 'Nu', 'Sh'}));

disp(' ');
disp('--- Thermophoresis (Nt) ---');
disp(array2table(results.Nt, ...
    'VariableNames', {'Nt', 'Cf', 'Nu', 'Sh'}));

disp(' ');
disp('--- Prandtl Number (Pr) ---');
disp(array2table(results.Pr, ...
    'VariableNames', {'Pr', 'Cf', 'Nu', 'Sh'}));

disp(' ');
disp('--- Casson Parameter (beta) ---');
disp(array2table(results.Beta, ...
    'VariableNames', {'Beta', 'Cf', 'Nu', 'Sh'}));

disp(' ');
disp('--- Schmidt Number (Sc) ---');
disp(array2table(results.Sc, ...
    'VariableNames', {'Sc', 'Cf', 'Nu', 'Sh'}));

disp(' ');
disp('--- Reynolds Number (Re) ---');
disp(array2table(results.Re, ...
    'VariableNames', {'Re', 'Cf', 'Nu', 'Sh'}));

%% ============================================================
% SAVE RESULTS TO EXCEL
%==============================================================

resultsFolder = fullfile(pwd, 'Results', 'ParameterImpact');

if ~exist(resultsFolder, 'dir')
    mkdir(resultsFolder);
end

% Save all results to Excel
writetable(array2table(results.Ha, ...
    'VariableNames', {'Ha', 'Cf', 'Nu', 'Sh'}), ...
    fullfile(resultsFolder, 'Ha_Impact.xlsx'));

writetable(array2table(results.Ec, ...
    'VariableNames', {'Ec', 'Cf', 'Nu', 'Sh'}), ...
    fullfile(resultsFolder, 'Ec_Impact.xlsx'));

writetable(array2table(results.Kr, ...
    'VariableNames', {'Kr', 'Cf', 'Nu', 'Sh'}), ...
    fullfile(resultsFolder, 'Kr_Impact.xlsx'));

writetable(array2table(results.Nb, ...
    'VariableNames', {'Nb', 'Cf', 'Nu', 'Sh'}), ...
    fullfile(resultsFolder, 'Nb_Impact.xlsx'));

writetable(array2table(results.Nt, ...
    'VariableNames', {'Nt', 'Cf', 'Nu', 'Sh'}), ...
    fullfile(resultsFolder, 'Nt_Impact.xlsx'));

writetable(array2table(results.Pr, ...
    'VariableNames', {'Pr', 'Cf', 'Nu', 'Sh'}), ...
    fullfile(resultsFolder, 'Pr_Impact.xlsx'));

writetable(array2table(results.Beta, ...
    'VariableNames', {'Beta', 'Cf', 'Nu', 'Sh'}), ...
    fullfile(resultsFolder, 'Beta_Impact.xlsx'));

writetable(array2table(results.Sc, ...
    'VariableNames', {'Sc', 'Cf', 'Nu', 'Sh'}), ...
    fullfile(resultsFolder, 'Sc_Impact.xlsx'));

writetable(array2table(results.Re, ...
    'VariableNames', {'Re', 'Cf', 'Nu', 'Sh'}), ...
    fullfile(resultsFolder, 'Re_Impact.xlsx'));

fprintf('\n');
fprintf('Results saved to: %s\n', resultsFolder);

%% ============================================================
% GENERATE PLOTS
%==============================================================

fprintf('\n');
disp('Generating figures...');

% Create plots folder
plotsFolder = fullfile(resultsFolder, 'Figures');

if ~exist(plotsFolder, 'dir')
    mkdir(plotsFolder);
end

% Colors
colors = lines(3);
lineStyles = {'-', '--', '-.'};

% Parameter names and data
paramSets = {
    'Ha', results.Ha, 'Hartmann Number (Ha)';
    'Ec', results.Ec, 'Eckert Number (Ec)';
    'Kr', results.Kr, 'Chemical Reaction (Kr)';
    'Nb', results.Nb, 'Brownian Motion (Nb)';
    'Nt', results.Nt, 'Thermophoresis (Nt)';
    'Pr', results.Pr, 'Prandtl Number (Pr)';
    'Beta', results.Beta, 'Casson Parameter (\beta)';
    'Sc', results.Sc, 'Schmidt Number (Sc)';
    'Re', results.Re, 'Reynolds Number (Re)'
};

%% ============================================================
% PLOT: Skin Friction vs Parameters
%==============================================================

figure('Name', 'Skin Friction Impact', 'Color', 'w', 'Position', [100, 100, 1200, 800]);

for p = 1:length(paramSets)
    
    paramName = paramSets{p}{1};
    data = paramSets{p}{2};
    label = paramSets{p}{3};
    
    if ~isempty(data)
        
        subplot(3, 3, p);
        
        plot(data(:,1), data(:,2), 'o-', ...
            'LineWidth', 2, ...
            'MarkerSize', 8, ...
            'Color', colors(1,:));
        
        xlabel(label, 'FontSize', 11);
        ylabel('Skin Friction (C_f)', 'FontSize', 11);
        
        title(sprintf('Effect on Skin Friction'), 'FontSize', 12);
        
        grid on;
        box on;
        
        set(gca, 'FontSize', 10);
        
    end
    
end

sgtitle('Impact of Parameters on Skin Friction Coefficient', 'FontSize', 14, 'FontWeight', 'bold');

% Save figure
exportgraphics(gcf, fullfile(plotsFolder, 'SkinFriction_AllParameters.png'), ...
    'Resolution', 300);
savefig(gcf, fullfile(plotsFolder, 'SkinFriction_AllParameters.fig'));

%% ============================================================
% PLOT: Nusselt Number vs Parameters
%==============================================================

figure('Name', 'Nusselt Number Impact', 'Color', 'w', 'Position', [100, 100, 1200, 800]);

for p = 1:length(paramSets)
    
    paramName = paramSets{p}{1};
    data = paramSets{p}{2};
    label = paramSets{p}{3};
    
    if ~isempty(data)
        
        subplot(3, 3, p);
        
        plot(data(:,1), data(:,3), 'o-', ...
            'LineWidth', 2, ...
            'MarkerSize', 8, ...
            'Color', colors(2,:));
        
        xlabel(label, 'FontSize', 11);
        ylabel('Nusselt Number (Nu)', 'FontSize', 11);
        
        title(sprintf('Effect on Nusselt Number'), 'FontSize', 12);
        
        grid on;
        box on;
        
        set(gca, 'FontSize', 10);
        
    end
    
end

sgtitle('Impact of Parameters on Nusselt Number', 'FontSize', 14, 'FontWeight', 'bold');

% Save figure
exportgraphics(gcf, fullfile(plotsFolder, 'NusseltNumber_AllParameters.png'), ...
    'Resolution', 300);
savefig(gcf, fullfile(plotsFolder, 'NusseltNumber_AllParameters.fig'));

%% ============================================================
% PLOT: Sherwood Number vs Parameters
%==============================================================

figure('Name', 'Sherwood Number Impact', 'Color', 'w', 'Position', [100, 100, 1200, 800]);

for p = 1:length(paramSets)
    
    paramName = paramSets{p}{1};
    data = paramSets{p}{2};
    label = paramSets{p}{3};
    
    if ~isempty(data)
        
        subplot(3, 3, p);
        
        plot(data(:,1), data(:,4), 'o-', ...
            'LineWidth', 2, ...
            'MarkerSize', 8, ...
            'Color', colors(3,:));
        
        xlabel(label, 'FontSize', 11);
        ylabel('Sherwood Number (Sh)', 'FontSize', 11);
        
        title(sprintf('Effect on Sherwood Number'), 'FontSize', 12);
        
        grid on;
        box on;
        
        set(gca, 'FontSize', 10);
        
    end
    
end

sgtitle('Impact of Parameters on Sherwood Number', 'FontSize', 14, 'FontWeight', 'bold');

% Save figure
exportgraphics(gcf, fullfile(plotsFolder, 'SherwoodNumber_AllParameters.png'), ...
    'Resolution', 300);
savefig(gcf, fullfile(plotsFolder, 'SherwoodNumber_AllParameters.fig'));

%% ============================================================
% COMBINED PLOT: Cf, Nu, Sh for Each Parameter
%==============================================================

for p = 1:length(paramSets)
    
    paramName = paramSets{p}{1};
    data = paramSets{p}{2};
    label = paramSets{p}{3};
    
    if ~isempty(data)
        
        figure('Name', sprintf('Combined_%s', paramName), ...
            'Color', 'w', ...
            'Position', [100, 100, 900, 600]);
        
        hold on;
        
        plot(data(:,1), data(:,2), 'o-', ...
            'LineWidth', 2.5, ...
            'MarkerSize', 10, ...
            'Color', colors(1,:));
        
        plot(data(:,1), data(:,3), 's-', ...
            'LineWidth', 2.5, ...
            'MarkerSize', 10, ...
            'Color', colors(2,:));
        
        plot(data(:,1), data(:,4), 'd-', ...
            'LineWidth', 2.5, ...
            'MarkerSize', 10, ...
            'Color', colors(3,:));
        
        xlabel(label, 'FontSize', 14);
        ylabel('Engineering Quantities', 'FontSize', 14);
        
        title(sprintf('Effect of %s on Engineering Quantities', label), ...
            'FontSize', 15, 'FontWeight', 'bold');
        
        legend({'C_f', 'Nu', 'Sh'}, ...
            'Location', 'best', ...
            'FontSize', 12);
        
        grid on;
        box on;
        
        set(gca, 'FontSize', 12, 'LineWidth', 1.2);
        
        % Save combined figure
        exportgraphics(gcf, fullfile(plotsFolder, sprintf('Combined_%s.png', paramName)), ...
            'Resolution', 300);
        savefig(gcf, fullfile(plotsFolder, sprintf('Combined_%s.fig', paramName)));
        
        close(gcf);
        
    end
    
end

%% ============================================================
% CREATE SUMMARY TABLE FOR THESIS
%==============================================================

% Compute sensitivity (percentage change) for each parameter

sensitivityData = [];

for p = 1:length(paramSets)
    
    paramName = paramSets{p}{1};
    data = paramSets{p}{2};
    
    if ~isempty(data) && size(data,1) >= 2
        
        % Sensitivity: (max - min) / min * 100
        Cf_min = min(data(:,2));
        Cf_max = max(data(:,2));
        Nu_min = min(data(:,3));
        Nu_max = max(data(:,3));
        Sh_min = min(data(:,4));
        Sh_max = max(data(:,4));
        
        Cf_sens = (Cf_max - Cf_min) / max(abs(Cf_min), eps) * 100;
        Nu_sens = (Nu_max - Nu_min) / max(abs(Nu_min), eps) * 100;
        Sh_sens = (Sh_max - Sh_min) / max(abs(Sh_min), eps) * 100;
        
        sensitivityData = [sensitivityData; ...
            {paramName, Cf_sens, Nu_sens, Sh_sens}];
        
    end
    
end

% Create and display sensitivity table
if ~isempty(sensitivityData)
    
    sensitivityTable = table(...
        sensitivityData(:,1), ...
        cell2mat(sensitivityData(:,2)), ...
        cell2mat(sensitivityData(:,3)), ...
        cell2mat(sensitivityData(:,4)), ...
        'VariableNames', {'Parameter', 'Cf_Sensitivity_Percent', 'Nu_Sensitivity_Percent', 'Sh_Sensitivity_Percent'});
    
    disp(' ');
    disp('========================================================');
    disp(' PARAMETER SENSITIVITY ANALYSIS');
    disp('========================================================');
    disp(' ');
    disp('(Percentage change from min to max)');
    disp(sensitivityTable);
    
    % Save sensitivity table
    writetable(sensitivityTable, fullfile(resultsFolder, 'ParameterSensitivity.xlsx'));
    
end

%% ============================================================
% FINAL SUMMARY
%==============================================================

fprintf('\n');
disp('========================================================');
disp(' PARAMETER IMPACT STUDY COMPLETED');
disp('========================================================');
fprintf('\n');
fprintf('Results saved to:\n');
fprintf('  %s\n', resultsFolder);
fprintf('\n');
fprintf('Generated files:\n');
fprintf('  - Individual parameter Excel files (*.xlsx)\n');
fprintf('  - Parameter sensitivity analysis\n');
fprintf('  - Combined figures for each parameter\n');
fprintf('  - Summary figures for Cf, Nu, Sh\n');
fprintf('\n');
disp('========================================================');

fprintf('\n');
disp('End of parameter impact study.');