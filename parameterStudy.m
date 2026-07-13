function parameterStudy(parameterName,parameterValues)
%==============================================================
% PARAMETERSTUDY
%
% Generic parameter study
%
% Supported parameters:
%   Ha
%   beta
%   Pr
%   Nb
%   Nt
%   Ec
%   Kr
%
%==============================================================

close all

nCases = length(parameterValues);

colors = lines(nCases);

Velocity      = cell(nCases,1);
Temperature   = cell(nCases,1);
Concentration = cell(nCases,1);

Radius = [];

%% ==========================================================
% Run Simulations
%==========================================================

for k = 1:nCases

    fprintf('\n====================================\n');
    fprintf('%s = %.4f\n',parameterName,parameterValues(k));
    fprintf('====================================\n');

    %% Initialize

    model = initializeSimulation();

    %% Disable pressure correction

    model.par.usePressureCorrection = false;

    %% ------------------------------------------------------
    % Modify selected parameter
    %% ------------------------------------------------------

    switch lower(parameterName)

        case 'ha'

            model.par.Ha = parameterValues(k);

        case 'beta'

            model.par.beta = parameterValues(k);

            % Recompute Casson viscosity
            model.prop.muEff = cassonViscosity( ...
                model.prop.mu_hnf,...
                model.par.beta);

        case 'pr'

            model.par.Pr = parameterValues(k);

        case 'nb'

            model.par.Nb = parameterValues(k);

        case 'nt'

            model.par.Nt = parameterValues(k);

        case 'ec'

            model.par.Ec = parameterValues(k);

        case 'kr'

            model.par.Kr = parameterValues(k);

        otherwise

            error('Unknown parameter "%s".',parameterName);

    end

    %% Run Solver

    model = timeMarching(model);

    %% Mid-plane

    mid = round(model.mesh.Nz/2);

    Radius = model.mesh.r(:,mid);

    Velocity{k}      = model.fields.u(:,mid);
    Temperature{k}   = model.fields.theta(:,mid);
    Concentration{k} = model.fields.phi(:,mid);

end

%% ==========================================================
% Output Folder
%==========================================================

folder = fullfile('Results',parameterName);

if ~exist(folder,'dir')
    mkdir(folder);
end

%% ==========================================================
% Velocity
%==========================================================

fig = figure('Color','w');

hold on

for k = 1:nCases

    plot(Radius,...
         Velocity{k},...
         'LineWidth',2,...
         'Color',colors(k,:));

end

xlabel('Radial Coordinate, r','FontSize',12)
ylabel('Dimensionless Velocity','FontSize',12)

title(['Effect of ',parameterName,' on Velocity'],'FontSize',13)

legend(makeLegend(parameterName,parameterValues),...
       'Location','best')

grid on
box on

saveas(fig,fullfile(folder,...
    [parameterName '_Velocity.png']));

close(fig)

%% ==========================================================
% Temperature
%==========================================================

fig = figure('Color','w');

hold on

for k = 1:nCases

    plot(Radius,...
         Temperature{k},...
         'LineWidth',2,...
         'Color',colors(k,:));

end

xlabel('Radial Coordinate, r','FontSize',12)
ylabel('Dimensionless Temperature','FontSize',12)

title(['Effect of ',parameterName,' on Temperature'],'FontSize',13)

legend(makeLegend(parameterName,parameterValues),...
       'Location','best')

grid on
box on

saveas(fig,fullfile(folder,...
    [parameterName '_Temperature.png']));

close(fig)

%% ==========================================================
% Concentration
%==========================================================

fig = figure('Color','w');

hold on

for k = 1:nCases

    plot(Radius,...
         Concentration{k},...
         'LineWidth',2.5,...
         'Color',colors(k,:));

end

xlabel('Radial Coordinate, r','FontSize',12)
ylabel('Dimensionless Concentration','FontSize',12)

title(['Effect of ',parameterName,' on Concentration'],'FontSize',13)

legend(makeLegend(parameterName,parameterValues),...
       'Location','best')

grid on
box on

saveas(fig,fullfile(folder,...
    [parameterName '_Concentration.png']));

close(fig)

fprintf('\n');
fprintf('%s study completed successfully.\n',parameterName);

end