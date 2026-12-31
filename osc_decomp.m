function [param,AIC,state] = osc_decomp(Y,fs,K_max,varargin)
% OSC_DECOMP Fit oscillator models to a univariate or multivariate time series.
% Input:
%    Y:             Time series (1 x T, or J variables x T)
%    fs:            Observations per unit of time (scalar)
%    K_max:         Maximum number of oscillators (integer), default = 5
%    Optional, after K_max:
%    likelihood:    'whittle' or 'kalman'. If omitted, Kalman is used below 500
%                   samples for one variable or below 200 for multiple variables,
%                   and Whittle otherwise (including at the cutoffs).
%    [lower upper]: Frequency range for Whittle fitting, default = [0 fs/2]
%    ss_interval:   Fourier-bin stride for Whittle (integer), default = 1
%    'Solver':      'fmincon' (default) or 'fminunc' (quasi-Newton in
%                   transformed coordinates)
%    'FixedOrder':  true to fit only K = K_max and return scalar structs
%    'Grow':        optionally screen one extra multivariate Whittle start
%                   from the preceding order (default false)
% Requesting only parameters and AIC skips state smoothing.
%
% Output:
%    param:         1 x K_max struct array. param(K) holds the K-oscillator fit.
%       .a          Damping factors (1 x K)
%       .f          Center frequencies in cycles per unit time (1 x K)
%       .sigma2     Innovation variances (1 x K)
%       .c          Loading pairs for variables 2..J (2*(J-1) x K)
%                   Column k corresponds to oscillator k. Empty (0 x K) for J=1.
%       .tau2       Observation noise variance (scalar)
%    AIC:           AIC for each K (1 x K_max). With full band and stride 1,
%                   use the Gaussian likelihood at the fitted parameters.
%                   This gives an approximate AIC for Whittle estimates.
%                   Restricted bands or larger strides use Whittle on the fitted bins.
%    state:         1 x K_max struct array. state(K) holds the smoothed states.
%       .mean       State means (2*K x T), two consecutive rows per oscillator
%       .cov        State covariance at each time point (2*K x 2*K x T)
%       .phase      Phases in radians relative to the first variable (K x T)
%
% Use [~,K] = min(AIC) to select param(K) and state(K). For example:
%    [param,AIC,state] = osc_decomp(Y,fs,5);
%    [~,K] = min(AIC);
%    f = param(K).f;
%    waveform = state(K).mean(1:2:end,:);
% With 'FixedOrder',true, use param.f and state.mean directly.
% Both likelihoods use multitaper spectral initialization.
% Example: osc_decomp(Y,fs,5,'whittle',[1 40]) fits K = 1:5 over 1-40 Hz.
% osc_decomp(Y,fs,'Solver','fminunc') uses the default maximum order and
% automatic likelihood.
    if nargin >= 3
        varargin = [{K_max},varargin];
    end
    if iscolumn(Y) && ~isscalar(Y)
        error('osc_decomp:Orientation', ...
            'Y must have one row per variable. Pass a univariate series as a row vector.');
    end
    kalman_cutoff = 200;
    if size(Y,1) == 1
        kalman_cutoff = 500;
    end
    [objective,bins,ss_interval,orders,solver,grow,score_whittle] = osc_parse_fit_options( ...
        size(Y,2),fs,kalman_cutoff,varargin);
    % An integer-typed rate would make the exported parameters integer-valued.
    fs = double(fs);
    [param,AIC,state] = osc_fit_model_orders( ...
        Y,fs,orders,objective,ss_interval,bins,solver,score_whittle,grow,nargout);
end
