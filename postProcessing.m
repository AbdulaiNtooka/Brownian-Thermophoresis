function model = postProcessing(model)
%==============================================================
% POSTPROCESSING
%
% Generates all figures and engineering quantities.
%
% MATLAB R2024a
%==============================================================

%% ----------------------------------------------------------
% Short names
%% ----------------------------------------------------------

mesh = model.mesh;

u     = model.fields.u;
theta = model.fields.theta;
phi   = model.fields.phi;

Nz  = mesh.Nz;
mid = round(Nz/2);

r = mesh.r(:,mid);
z = mesh.z(1,:);

%% ----------------------------------------------------------
% Results Folder
%% ----------------------------------------------------------

if ~isfield(model,'paths')

    model.paths.results = fullfile(pwd,'Results');

end

resultsFolder = model.paths.results;

if ~exist(resultsFolder,'dir')
    mkdir(resultsFolder);
end

%% ----------------------------------------------------------
% Solution Statistics
%% ----------------------------------------------------------

model.results.maxVelocity      = max(u(:));
model.results.minVelocity      = min(u(:));

model.results.maxTemperature   = max(theta(:));
model.results.minTemperature   = min(theta(:));

model.results.maxConcentration = max(phi(:));
model.results.minConcentration = min(phi(:));

%% ----------------------------------------------------------
% Velocity Profile
%% ----------------------------------------------------------

plotAndSave( ...
    u(:,mid), ...
    r, ...
    'Dimensionless Velocity', ...
    'Radial Coordinate', ...
    'Velocity Profile', ...
    fullfile(resultsFolder,'VelocityProfile'));

%% ----------------------------------------------------------
% Temperature Profile
%% ----------------------------------------------------------

plotAndSave( ...
    theta(:,mid), ...
    r, ...
    'Dimensionless Temperature', ...
    'Radial Coordinate', ...
    'Temperature Profile', ...
    fullfile(resultsFolder,'TemperatureProfile'));

%% ----------------------------------------------------------
% Concentration Profile
%% ----------------------------------------------------------

plotAndSave( ...
    phi(:,mid), ...
    r, ...
    'Dimensionless Concentration', ...
    'Radial Coordinate', ...
    'Concentration Profile', ...
    fullfile(resultsFolder,'ConcentrationProfile'));

%% ----------------------------------------------------------
% Velocity Contour
%% ----------------------------------------------------------

contourAndSave( ...
    mesh.z,...
    mesh.r,...
    u,...
    'Velocity Contours',...
    fullfile(resultsFolder,'VelocityContour'));

%% ----------------------------------------------------------
% Temperature Contour
%% ----------------------------------------------------------

contourAndSave( ...
    mesh.z,...
    mesh.r,...
    theta,...
    'Temperature Contours',...
    fullfile(resultsFolder,'TemperatureContour'));

%% ----------------------------------------------------------
% Concentration Contour
%% ----------------------------------------------------------

contourAndSave( ...
    mesh.z,...
    mesh.r,...
    phi,...
    'Concentration Contours',...
    fullfile(resultsFolder,'ConcentrationContour'));

%% ----------------------------------------------------------
% Velocity Surface
%% ----------------------------------------------------------

surfaceAndSave( ...
    mesh.z,...
    mesh.r,...
    u,...
    'Velocity Surface',...
    'Velocity',...
    fullfile(resultsFolder,'VelocitySurface'));

%% ----------------------------------------------------------
% Temperature Surface
%% ----------------------------------------------------------

surfaceAndSave( ...
    mesh.z,...
    mesh.r,...
    theta,...
    'Temperature Surface',...
    'Temperature',...
    fullfile(resultsFolder,'TemperatureSurface'));

%% ----------------------------------------------------------
% Concentration Surface
%% ----------------------------------------------------------

surfaceAndSave( ...
    mesh.z,...
    mesh.r,...
    phi,...
    'Concentration Surface',...
    'Concentration',...
    fullfile(resultsFolder,'ConcentrationSurface'));

%% ----------------------------------------------------------
% Engineering Quantities
%% ----------------------------------------------------------

tauw = zeros(1,Nz);
Nu   = zeros(1,Nz);
Sh   = zeros(1,Nz);

for j = 1:Nz

    rj = mesh.r(:,j);

    dr = rj(end)-rj(end-1);

    dudr = (u(end,j)-u(end-1,j))/dr;

    dTdr = (theta(end,j)-theta(end-1,j))/dr;

    dCdr = (phi(end,j)-phi(end-1,j))/dr;

    tauw(j) = model.prop.muEff*dudr;

    Nu(j) = -dTdr;

    Sh(j) = -dCdr;

end

model.results.wallShearStress = tauw;
model.results.Nusselt = Nu;
model.results.Sherwood = Sh;

%% ----------------------------------------------------------
% Engineering Plots
%% ----------------------------------------------------------

plotAndSave( ...
    z,...
    tauw,...
    'Axial Coordinate',...
    'Wall Shear Stress',...
    'Wall Shear Stress',...
    fullfile(resultsFolder,'WallShearStress'));

plotAndSave( ...
    z,...
    Nu,...
    'Axial Coordinate',...
    'Nusselt Number',...
    'Local Nusselt Number',...
    fullfile(resultsFolder,'NusseltNumber'));

plotAndSave( ...
    z,...
    Sh,...
    'Axial Coordinate',...
    'Sherwood Number',...
    'Local Sherwood Number',...
    fullfile(resultsFolder,'SherwoodNumber'));

%% ----------------------------------------------------------
% Convergence Plot
%% ----------------------------------------------------------

if isfield(model.history,'residual') && ...
        ~isempty(model.history.residual)

    fig = figure('Color','w');

    semilogy(model.history.residual,...
             '-o',...
             'LineWidth',2,...
             'MarkerSize',5);

    xlabel('Nonlinear Iteration');
    ylabel('Maximum Relative Residual');

    title('Nonlinear Convergence');

    grid on
    box on

    safeExport(fig,...
        fullfile(resultsFolder,'ConvergenceHistory'));

    close(fig);

end

%% ----------------------------------------------------------
% Numerical Summary
%% ----------------------------------------------------------

Summary = table( ...
    model.results.maxVelocity,...
    model.results.maxTemperature,...
    model.results.maxConcentration,...
    max(tauw),...
    max(Nu),...
    max(Sh),...
    'VariableNames',{ ...
    'MaxVelocity',...
    'MaxTemperature',...
    'MaxConcentration',...
    'MaxWallShear',...
    'MaxNusselt',...
    'MaxSherwood'});

writetable( ...
    Summary,...
    fullfile(resultsFolder,'NumericalSummary.xlsx'));

Engineering = table( ...
    z(:),...
    tauw(:),...
    Nu(:),...
    Sh(:),...
    'VariableNames',{ ...
    'AxialCoordinate',...
    'WallShearStress',...
    'NusseltNumber',...
    'SherwoodNumber'});

writetable( ...
    Engineering,...
    fullfile(resultsFolder,'EngineeringQuantities.xlsx'));

save(fullfile(resultsFolder,'SimulationResults.mat'),'model');

disp('Post-processing Complete');
%% ==========================================================
% Helper Function
%==========================================================
function plotAndSave(x,y,xLabel,yLabel,plotTitle,fileName)

fig = figure('Color','w');

plot(x,y,'LineWidth',2);

xlabel(xLabel,'FontSize',12);
ylabel(yLabel,'FontSize',12);

title(plotTitle,'FontSize',13);

grid on
box on

safeExport(fig,fileName);

close(fig);

end

%% ==========================================================
% Helper Function
%==========================================================
function contourAndSave(X,Y,Z,plotTitle,fileName)

fig = figure('Color','w');

contourf(X,Y,Z,30,'LineStyle','none');

colorbar

xlabel('Axial Coordinate','FontSize',12);
ylabel('Radial Coordinate','FontSize',12);

title(plotTitle,'FontSize',13);

grid on
box on

safeExport(fig,fileName);

close(fig);

end

%% ==========================================================
% Helper Function
%==========================================================
function surfaceAndSave(X,Y,Z,plotTitle,zLabel,fileName)

fig = figure('Color','w');

surf(X,Y,Z,...
    'EdgeColor','none',...
    'FaceColor','interp');

view(45,30);

xlabel('Axial Coordinate','FontSize',12);
ylabel('Radial Coordinate','FontSize',12);
zlabel(zLabel,'FontSize',12);

title(plotTitle,'FontSize',13);

colorbar

grid on
box on

safeExport(fig,fileName);

close(fig);

end

%% ==========================================================
% Helper Function
%==========================================================
function safeExport(figHandle,fileName)

try

    if isempty(figHandle)
        return
    end

    if ~ishandle(figHandle)
        return
    end

    [folder,name,~] = fileparts(fileName);

    if ~exist(folder,'dir')
        mkdir(folder);
    end

    drawnow;

    exportgraphics( ...
        figHandle,...
        fullfile(folder,[name '.png']),...
        'Resolution',300);

    savefig( ...
        figHandle,...
        fullfile(folder,[name '.fig']));

catch ME

    fprintf('\n');
    fprintf('Could not export figure:\n');
    fprintf('%s\n',fileName);
    fprintf('%s\n',ME.message);

end

end
end