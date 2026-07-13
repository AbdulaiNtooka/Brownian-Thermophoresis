function model = timeMarching(model)
%==============================================================
% TIMEMARCHING
%
% Controls transient integration of the coupled solver.
%
% MATLAB R2024a
%==============================================================

par = model.par;

%% ----------------------------------------------------------
% Number of time steps
%% ----------------------------------------------------------

if par.developmentMode

    nSteps = par.maxDevelopmentSteps;

    fprintf('\n');
    disp('====================================')
    disp(' DEVELOPMENT MODE ENABLED ')
    disp('====================================')

else

    nSteps = round(par.tFinal/par.dt);

end

fprintf('\n');
fprintf('Beginning Time Integration...\n');
fprintf('Total Time Steps : %d\n',nSteps);

%% CPU timer

cpuTotal = tic;

%% ==========================================================
% Time Loop
%==========================================================

for n = 1:nSteps

    cpuStep = tic;

    %% Current time

    model.time.step    = n;
    model.time.current = n*par.dt;

    model.status.timeStep = n;

    if par.verbose

        fprintf('\n');
        fprintf('---------------------------------------------\n');
        fprintf('Time Step %d of %d\n',n,nSteps);
        fprintf('Current Time = %.6f\n',model.time.current);

    end

    %% Nonlinear Solver

    model = nonlinearIteration(model);

    %% ------------------------------------------------------
    % Check nonlinear convergence
    %% ------------------------------------------------------

    if ~model.status.converged

        fprintf('\n');
        fprintf('---------------------------------------------\n');
        fprintf('Nonlinear solver did not converge.\n');
        fprintf('Reason : %s\n',model.status.message);

        if ~isempty(model.history.residual)

            fprintf('Final Residual : %.3e\n', ...
                model.history.residual(end));

        end

        fprintf('---------------------------------------------\n');

        break

    end

    %% ------------------------------------------------------
    % Store history
    %% ------------------------------------------------------

    model.history.time(end+1) = model.time.current;
    model.history.cpu(end+1)  = toc(cpuStep);

    if par.verbose

        fprintf('Completed Time Step %d\n',n);

    end

end

%% ==========================================================
% Simulation Summary
%==========================================================

model.history.totalCPU = toc(cpuTotal);

fprintf('\n');
disp('Time Integration Complete')

fprintf('Total CPU Time : %.3f seconds\n', ...
        model.history.totalCPU);

if ~isempty(model.history.residual)

    fprintf('Final Residual : %.3e\n', ...
        model.history.residual(end));

end

end