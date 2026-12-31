function [osc_param,osc_AIC,osc_mean,osc_cov,osc_phase] = osc_decomp(Y,fs,MAX_OSC,varargin)
% OSC_DECOMP Fit oscillator models to a row vector or channels-by-time matrix.
% Input:
%    Y:             Time series (1 x T, or J channels x T)
%    fs:            Sampling frequency in Hz (scalar)
%    MAX_OSC:       Maximum number of oscillators (integer), default = 5
%    Optional, after MAX_OSC:
%    likelihood:    'whittle' or 'kalman'. If omitted, Kalman is used below 500
%                   samples for one channel or below 200 for multiple channels,
%                   and Whittle otherwise (including at the cutoffs).
%    [lower upper]: Frequency range in Hz fitted by Whittle, default = [0 fs/2]
%    ss_interval:   Fourier-bin stride for Whittle (integer), default = 1
%    'Solver':      'fmincon' (default) or 'fminunc' (quasi-Newton in
%                   transformed coordinates)
%    'FixedOrder':  true to fit only K = MAX_OSC and return one model slice
%    'Grow':        optionally screen one extra multichannel Whittle start
%                   from the preceding order (default false)
% Requesting only parameters and AIC skips state smoothing.
%
% Output:
%    osc_param:     Estimated parameters (MAX_OSC x (2J+1)*MAX_OSC+1). Row K holds
%                   [a_1..a_K, f_1..f_K (Hz), sigma2_1..sigma2_K,
%                    loading pairs for channels 2..J, tau2], padded with zeros
%    osc_AIC:       AIC for each K (1 x MAX_OSC). With full band and stride 1,
%                   use the Gaussian likelihood at the fitted parameters.
%                   This gives an approximate AIC for Whittle estimates.
%                   Restricted bands or larger strides use Whittle on the fitted bins.
%    osc_mean:      Smoothed state means (2*MAX_OSC x T x MAX_OSC)
%    osc_cov:       Smoothed state covariances (2*MAX_OSC x 2*MAX_OSC x T x MAX_OSC)
%    osc_phase:     Oscillator phases in radians (MAX_OSC x T x MAX_OSC)
%
% Both likelihoods use multitaper spectral initialization.
% Example: osc_decomp(Y,fs,5,'whittle',[1 40]) fits K = 1:5 over 1-40 Hz.
% osc_decomp(Y,fs,'Solver','fminunc') uses the default maximum order and
% automatic likelihood.
    if nargin >= 3
        varargin = [{MAX_OSC},varargin];
    end
    if iscolumn(Y) && ~isscalar(Y)
        error('osc_decomp:Orientation', ...
            'Y must be channels by time. Pass a single channel as a row vector.');
    end
    kalman_cutoff = 200;
    if size(Y,1) == 1
        kalman_cutoff = 500;
    end
    [objective,bins,ss_interval,orders,solver,grow,score_whittle] = osc_parse_fit_options( ...
        size(Y,2),fs,kalman_cutoff,varargin);
    % An integer-typed rate would make the exported parameters integer-valued.
    fs = double(fs);
    [osc_param,osc_AIC,osc_mean,osc_cov,osc_phase] = osc_fit_model_orders( ...
        Y,fs,orders,objective,ss_interval,bins,solver,score_whittle,grow,nargout);
end
