function [param,aic,mu,covariance,phase] = osc_fit_model_orders(Y,fs,orders,objective,ss_interval,bins,solver,score_whittle,grow,requested)
% Fit the requested oscillator counts and collect their AICs and channel-1-referenced outputs.
% Input:
%    Y:             Data (J x T)
%    fs:            Sampling frequency (double)
%    orders:        Numbers of oscillators to fit (vector)
%    objective:     'whittle' or 'kalman'
%    ss_interval:   Fourier-bin stride for Whittle (integer)
%    bins:          One-based Fourier indices in the frequency range
%    solver:        'fmincon' or 'fminunc'
%    score_whittle: Use fitted-bin Whittle scores for restricted bands or strides
%    grow:          Enable screening from K-1 for multichannel Whittle fits
%    requested:     Number of outputs requested by the caller of osc_decomp
% Output:
%    param:         One row per order in the osc_decomp parameter layout
%    aic:           AIC per order (1 x numel(orders))
%    mu:            Smoothed state means (2*max(orders) x T x numel(orders))
%    covariance:    Smoothed state covariances (2*max(orders) x 2*max(orders) x T x numel(orders))
%    phase:         Oscillator phases (max(orders) x T x numel(orders))
%
% Each state pair is rotated and scaled so that channel 1 loads it as [1 0].
    [J,T] = size(Y);
    if nargin<9, grow = false; end
    if nargin<10, requested = nargout; end
    grow = grow && J>1 && strcmp(objective,'whittle') && numel(orders)>1;
    previous = [];
    MAX_OSC = max(orders);
    n_models = numel(orders);
    param = zeros(n_models,(2*J+1)*MAX_OSC+1);
    aic = zeros(1,n_models);
    mu = []; covariance = []; phase = [];
    if requested>=3, mu = zeros(2*MAX_OSC,T,n_models); end
    if requested>=4, covariance = zeros(2*MAX_OSC,2*MAX_OSC,T,n_models); end
    if requested>=5, phase = zeros(MAX_OSC,T,n_models); end
    for model=1:n_models
        K = orders(model);
        [a,theta,B,tau,state,nll,previous] = osc_fit_single_order( ...
            Y,fs,K,objective,ss_interval,bins,solver,score_whittle,requested,grow,previous);
        n = 2*K;
        transform = zeros(n);
        sigma2 = zeros(1,K);
        mixing = zeros(2,J-1,K);
        for k=1:K
            pair = 2*k-1:2*k;
            row = B(1,pair);
            amplitude = hypot(row(1),row(2));
            if amplitude==0
                if any(B(:,pair)~=0,'all')
                    error('osc_decomp:PhaseReference', ...
                        'Oscillator %d has zero loading on channel 1. Reorder channels to export the public parameters.',k);
                end
                continue
            end
            direction = row/amplitude;
            rotation = [direction; -direction(2) direction(1)];
            transform(pair,pair) = amplitude*rotation;
            mixing(:,:,k) = (B(2:end,pair)*rotation'/amplitude)';
            sigma2(k) = amplitude^2*(-expm1(2*log(a(k))));
        end
        physical = [a(:)' theta(:)'*fs/(2*pi) sigma2 mixing(:)' tau^2];
        if any(~isfinite(physical))
            error('osc_decomp:PhaseReference','Public channel-1 parameters overflowed. Reorder channels.');
        end
        param(model,1:numel(physical)) = physical;
        if requested>=2
            aic(model) = 2*nll+2*((2*J+1)*K+1);
        end
        if requested<3, continue; end
        means = transform*state.mean;
        mu(1:n,:,model) = means;
        if requested<4, continue; end
        factors = pagemtimes(transform,state.sqrt_cov);
        covariance(1:n,1:n,:,model) = pagemtimes(factors,'none',factors,'transpose');
        if requested<5, continue; end
        phase(1:K,:,model) = atan2(means(2:2:end,:),means(1:2:end,:));
    end
end
