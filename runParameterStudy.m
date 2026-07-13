clear
clc
close all

HaValues = [0 1 2 3 4];

for k = 1:length(HaValues)

    fprintf('\n====================================\n');
    fprintf('Running Ha = %.2f\n',HaValues(k));
    fprintf('====================================\n');

    model = initializeSimulation();

    model.par.usePressureCorrection = false;

    model.par.Ha = HaValues(k);

    model = timeMarching(model);

    model = postProcessing(model);

    folder = fullfile('Results',...
        sprintf('Ha_%g',HaValues(k)));

    if ~exist(folder,'dir')
        mkdir(folder);
    end

    save(fullfile(folder,'Simulation.mat'),'model');

end

disp('Hartmann study completed.')