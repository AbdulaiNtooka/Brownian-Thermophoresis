function pressure = pressureCorrection(pressure,flow,par,time)
%==============================================================
% PRESSURECORRECTION
%
% Pressure-flow correction with relaxation and
% divergence protection.
%
% MATLAB R2024a
%==============================================================

%% Prescribed flow rate

Qprescribed = pressure.Q0 * pressure.waveform(time);

%% Computed flow rate

Qcomputed = flow.Qmean;

%% Absolute flow error

flowError = Qprescribed - Qcomputed;

%% Relative error

relativeError = abs(flowError) / max(abs(Qprescribed),par.eps);

%% ----------------------------------------------------------
% Limit correction magnitude
%% ----------------------------------------------------------

maxCorrection = 0.05;

deltaP = par.lambdaP * flowError;

deltaP = max(min(deltaP,maxCorrection),-maxCorrection);

%% ----------------------------------------------------------
% Update pressure gradient
%% ----------------------------------------------------------

pressure.dpdz = pressure.dpdz + deltaP;

%% ----------------------------------------------------------
% Store information
%% ----------------------------------------------------------

pressure.relativeError = relativeError;

pressure.converged = relativeError < par.tol;

pressure.iteration = pressure.iteration + 1;

%% ----------------------------------------------------------
% History
%% ----------------------------------------------------------

pressure.history.iteration(end+1)   = pressure.iteration;
pressure.history.error(end+1)       = relativeError;
pressure.history.dpdz(end+1)        = pressure.dpdz;
pressure.history.Qcomputed(end+1)   = Qcomputed;
pressure.history.Qprescribed(end+1) = Qprescribed;

%% ----------------------------------------------------------
% Divergence detection
%% ----------------------------------------------------------

if numel(pressure.history.error) > 5

    recent = pressure.history.error(end-4:end);

    if all(diff(recent) > 0)

        warning('Pressure correction appears to be diverging.');

        pressure.converged = false;

        pressure.diverging = true;

    else

        pressure.diverging = false;

    end

else

    pressure.diverging = false;

end

end