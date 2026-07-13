function pressure = initializePressure()

%==============================================================
% INITIALIZEPRESSURE
%
% Initializes pressure-gradient iteration.
%==============================================================

pressure.dpdz = 1.0;

pressure.Q0 = 1.0;

pressure.waveform = @(t) 1.0;

pressure.relativeError = inf;

pressure.converged = false;

pressure.iteration = 0;

pressure.history.iteration = [];

pressure.history.dpdz = [];

pressure.history.Qcomputed = [];

pressure.history.Qprescribed = [];

pressure.history.error = [];
pressure.diverging = false;
end