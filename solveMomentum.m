function model = solveMomentum(model)
%==============================================================
% SOLVEMOMENTUM
%
% Solves the momentum equation for one nonlinear iteration.
%
% MATLAB R2024a
%==============================================================

%% ----------------------------------------------------------
% Short names
%% ----------------------------------------------------------

par      = model.par;
mesh     = model.mesh;
prop     = model.prop;
pressure = model.pressure;

Nr = mesh.Nr;
Nz = mesh.Nz;

%% Working copy

uIter = model.fields.u;

%% ----------------------------------------------------------
% Pressure iteration
%% ----------------------------------------------------------

for k = 1:par.maxPressureIterations

    %% Axial derivative

    dudz = computeAxialDerivative(uIter,mesh.dz);

    %% Radial velocity

    vIter = computeRadialVelocity(uIter,mesh);

    %% ------------------------------------------------------
    % Solve each axial station
    %% ------------------------------------------------------

    for j = 1:Nz

        r = mesh.r(:,j);

        %% Matrix

        [a,b,c] = assembleMomentumMatrix(r,par,prop);

        %% RHS

        rhs = assembleMomentumRHS( ...
    uIter(:,j),...
    vIter(:,j),...
    model.gradients,...
    j,...
    pressure.dpdz,...
    par,...
    prop);
        %% TDMA

        uColumn = tdma(a,b,c,rhs);

        %% Boundary conditions

        % Centreline symmetry

        uColumn(1) = uColumn(2);

        % Wall no-slip

        uColumn(end) = 0;

        %% Store

        uIter(:,j) = uColumn;

    end

    %% ------------------------------------------------------
    % Pressure correction (optional)
    %% ------------------------------------------------------

    if par.usePressureCorrection

        flow = computeFlowRate(uIter,mesh);

        pressure = pressureCorrection( ...
                        pressure,...
                        flow,...
                        par,...
                        model.time.current);

        %% Save history

        model.history.flowError(end+1) = ...
            pressure.relativeError;

        %% Display

        if par.verbose && ...
           mod(k,par.displayFrequency)==0

            fprintf(['Pressure Iteration %3d   ' ...
                     'Flow Error = %.3e\n'], ...
                     k,...
                     pressure.relativeError);

        end

        %% Divergence

        if pressure.diverging

            warning('Pressure correction diverged.');

            break

        end

        %% Pressure convergence

        if pressure.converged

            break

        end

    else

        % Pressure correction disabled.
        % Exit after one momentum solve.

        break

    end

end

%% ----------------------------------------------------------
% Store updated solution
%% ----------------------------------------------------------

model.fields.u = uIter;
model.fields.v = vIter;

model.pressure = pressure;

end