function meshIndependenceStudy()

clc
close all

%% Meshes to test

meshSizes = [50 100 150 200];

%% Storage

MaxVelocity      = zeros(length(meshSizes),1);
MaxTemperature   = zeros(length(meshSizes),1);
MaxConcentration = zeros(length(meshSizes),1);

CPU = zeros(length(meshSizes),1);

%% Loop

for k = 1:length(meshSizes)

    fprintf('\n=====================================\n');
    fprintf('Running Grid Nr = %d\n',meshSizes(k));
    fprintf('=====================================\n');

    model = initializeSimulation();

    %% Modify mesh

    model.par.Nr = meshSizes(k);

    %% Regenerate geometry and mesh

    model.geom = stenosisGeometry(model.par);
    model.mesh = generateMesh(model.par,model.geom);

    %% Reinitialize fields

    model.fields = initializeFields(model.mesh);

    %% Disable pressure correction

    model.par.usePressureCorrection = false;

    %% CPU timer

    tStart = tic;

    %% Solve

    model = timeMarching(model);

    CPU(k) = toc(tStart);

    %% Quantities

    MaxVelocity(k)      = max(model.fields.u(:));
    MaxTemperature(k)   = max(model.fields.theta(:));
    MaxConcentration(k) = max(model.fields.phi(:));

end

%% Relative error

VelocityError = zeros(size(MaxVelocity));

VelocityError(1) = NaN;

for k = 2:length(meshSizes)

    VelocityError(k) = ...
        abs(MaxVelocity(k)-MaxVelocity(k-1)) ...
       /abs(MaxVelocity(k))*100;

end

%% Table

GridStudy = table(...
    meshSizes',...
    MaxVelocity,...
    MaxTemperature,...
    MaxConcentration,...
    CPU,...
    VelocityError,...
    'VariableNames',{...
    'Nr',...
    'MaxVelocity',...
    'MaxTemperature',...
    'MaxConcentration',...
    'CPU',...
    'VelocityErrorPercent'});

disp(GridStudy)

%% Save

writetable(GridStudy,'GridIndependence.xlsx');

%% Plot

figure('Color','w')

plot(meshSizes,...
     MaxVelocity,...
     '-o',...
     'LineWidth',2);

xlabel('Number of Radial Nodes')

ylabel('Maximum Velocity')

title('Grid Independence Study')

grid on

saveas(gcf,'GridIndependence.png')

end