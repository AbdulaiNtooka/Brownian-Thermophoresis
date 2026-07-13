function model = nonlinearIteration(model)
%==============================================================
% NONLINEARITERATION
%
% Executes one nonlinear iteration for the coupled
% momentum, energy and concentration equations.
%
% MATLAB R2024a
%==============================================================

%% ------------------------------------------------------------
% Parameters
%% ------------------------------------------------------------

par = model.par;

if par.verbose
    fprintf('\n');
    disp('Beginning Nonlinear Iteration')
end

model.status.converged = false;

%% ============================================================
% Nonlinear Iteration Loop
%% ============================================================

for iter = 1:par.maxNonlinearIterations

    %% --------------------------------------------------------
    % Save previous solution
    %% --------------------------------------------------------

    uOld     = model.fields.u;
    thetaOld = model.fields.theta;
    phiOld   = model.fields.phi;

    %% ========================================================
    % Compute gradients from current solution
    %% ========================================================

    model.gradients = computeGradients(model);

    %% ========================================================
    % Solve Momentum Equation
    %% ========================================================

    model = solveMomentum(model);

    %% ========================================================
    % Update gradients after momentum
    %% ========================================================

    model.gradients = computeGradients(model);

    %% ========================================================
    % Solve Energy Equation
    %% ========================================================

    model = solveEnergy(model);

    %% ========================================================
    % Update gradients after energy
    %% ========================================================

    model.gradients = computeGradients(model);

    %% ========================================================
    % Solve Concentration Equation
    %% ========================================================

    model = solveConcentration(model);

    %% ========================================================
    % Final gradient update
    %% ========================================================

    model.gradients = computeGradients(model);

    %% ========================================================
    % Relative Residuals
    %% ========================================================

    resU = max( ...
        abs(model.fields.u(:)-uOld(:)) ./ ...
        (abs(model.fields.u(:))+par.eps));

    resTheta = max( ...
        abs(model.fields.theta(:)-thetaOld(:)) ./ ...
        (abs(model.fields.theta(:))+par.eps));

    resPhi = max( ...
        abs(model.fields.phi(:)-phiOld(:)) ./ ...
        (abs(model.fields.phi(:))+par.eps));

    %% Maximum residual

    maxResidual = max([resU,resTheta,resPhi]);

    %% ========================================================
    % Divergence detection
    %% ========================================================

    if iter > 1 && ~isempty(model.history.residual)

        previousResidual = model.history.residual(end);

        if maxResidual > 1.05*previousResidual

            model.status.converged = false;
            model.status.message = "Residual increasing.";

            if par.verbose

                fprintf('\n');
                fprintf('Residual increasing.\n');
                fprintf('Stopping nonlinear iteration.\n');

            end

            break

        end

    end

    %% ========================================================
    % Save convergence history
    %% ========================================================

    model.history.velocityResidual(end+1)      = resU;
    model.history.temperatureResidual(end+1)   = resTheta;
    model.history.concentrationResidual(end+1) = resPhi;
    model.history.residual(end+1)              = maxResidual;

    %% ========================================================
    % Solver status
    %% ========================================================

    model.status.nonlinearIteration = iter;

    %% ========================================================
    % Display
    %% ========================================================

    if par.verbose

        fprintf(['Iter %3d | ' ...
                 'Ru = %.3e | ' ...
                 'Rtheta = %.3e | ' ...
                 'Rphi = %.3e | ' ...
                 'Rmax = %.3e\n'], ...
                 iter,...
                 resU,...
                 resTheta,...
                 resPhi,...
                 maxResidual);

    end

    %% ========================================================
    % Convergence check
    %% ========================================================

    if maxResidual < par.tol

        model.status.converged = true;
        model.status.message = "Nonlinear convergence achieved.";

        if par.verbose

            fprintf('\n');
            fprintf('Nonlinear solver converged after %d iterations.\n',iter);

        end

        break

    end

end

%% ============================================================
%% ----------------------------------------------------------
% Final status
%% ----------------------------------------------------------

if model.status.converged

    model.status.message = ...
        "Nonlinear convergence achieved.";

else

    model.status.message = ...
        "Maximum nonlinear iterations reached.";

end

end