function bounds = osc_fit_bounds()
% Parameter bounds and numerical floors used by osc_decomp when fitting.
% Output:
%    bounds:        Struct with MinFrequency, MinDecay, MaxDecay, NoiseFloor,
%                   MaxNoise and PreconditionFloor
%
% Values are in the optimizer's units: frequencies theta in radians per
% sample, decay = -log(a) for damping factor a, and the observation noise
% standard deviation tau relative to the RMS of the data.
    bounds = struct( ...
        'MinFrequency', 1e-7, ...      % theta lies in [MinFrequency, pi - MinFrequency]
        'MinDecay', 1e-7, ...          % decay lies in [MinDecay, MaxDecay]
        'MaxDecay', 5, ...
        'NoiseFloor', 1e-10, ...       % tau lies in [NoiseFloor, MaxNoise]
        'MaxNoise', 10, ...
        'PreconditionFloor', 1e-10);   % floor on the data singular values in the preconditioner
end
