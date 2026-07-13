function study_Ha()

clc
close all

%% ==========================================================
% Hartmann Numbers
%==========================================================

HaValues = [0 1 2 3 4];

colors = lines(length(HaValues));

%% Storage

Velocity      = cell(length(HaValues),1);
Temperature   = cell(length(HaValues),1);
Concentration = cell(length(HaValues),1);

Radius = [];

%% ==========================================================
% Run Simulations
%==========================================================

for k = 1:length(HaValues)

    fprintf('\n====================================\n');
    fprintf('Running Ha = %.2f\n',HaValues(k));
    fprintf('====================================\n');

    model = initializeSimulation();

    %% Modify parameter

    model.par.Ha = HaValues(k);

    %% Pressure correction OFF

    model.par.usePressureCorrection = false;

    %% Run Solver

    model = timeMarching(model);

    %% Mid artery

    mid = round(model.mesh.Nz/2);

    Radius = model.mesh.r(:,mid);

    Velocity{k}      = model.fields.u(:,mid);
    Temperature{k}   = model.fields.theta(:,mid);
    Concentration{k} = model.fields.phi(:,mid);

end

%% ==========================================================
% Velocity Profile
%==========================================================

figure('Color','w');

hold on

for k = 1:length(HaValues)

    plot(Radius,...
         Velocity{k},...
         'LineWidth',2,...
         'Color',colors(k,:));

end

xlabel('Radial Coordinate, r','FontSize',13)
ylabel('Dimensionless Velocity, u','FontSize',13)

title('Effect of Hartmann Number on Velocity Profile','FontSize',14)

legend(compose('Ha = %.0f',HaValues),...
       'Location','best')

grid on
box on

set(gca,...
    'FontSize',12,...
    'LineWidth',1.2);

saveas(gcf,'Ha_VelocityProfile.png');

%% ==========================================================
% Temperature Profile
%==========================================================

figure('Color','w');

hold on

for k = 1:length(HaValues)

    plot(Radius,...
         Temperature{k},...
         'LineWidth',2,...
         'Color',colors(k,:));

end

xlabel('Radial Coordinate, r','FontSize',13)
ylabel('Dimensionless Temperature, \theta','FontSize',13)

title('Effect of Hartmann Number on Temperature Profile','FontSize',14)

legend(compose('Ha = %.0f',HaValues),...
       'Location','best')

grid on
box on

set(gca,...
    'FontSize',12,...
    'LineWidth',1.2);

saveas(gcf,'Ha_TemperatureProfile.png');

%% ==========================================================
% Concentration Profile
%==========================================================

figure('Color','w');

hold on

for k = 1:length(HaValues)

    plot(Radius,...
         Concentration{k},...
         'LineWidth',2,...
         'Color',colors(k,:));

end

xlabel('Radial Coordinate, r','FontSize',13)
ylabel('Dimensionless Concentration, \phi','FontSize',13)

title('Effect of Hartmann Number on Concentration Profile','FontSize',14)

legend(compose('Ha = %.0f',HaValues),...
       'Location','best')

grid on
box on

set(gca,...
    'FontSize',12,...
    'LineWidth',1.2);

saveas(gcf,'Ha_ConcentrationProfile.png');

fprintf('\n');
disp('Hartmann parameter study completed successfully.')

end