function [param,AIC,state] = osc_fit_model_orders(Y,fs,orders,objective,ss_interval,bins,solver,score_whittle,grow,requested)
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
%    param:         One struct per order, in the same order as AIC
%    AIC:           AIC per order (1 x numel(orders))
%    state:         One struct per order with mean, cov and phase when requested
%
% Each state pair is rotated and scaled so that channel 1 loads it as [1 0].
    J = size(Y,1);
    if nargin<9, grow = false; end
    if nargin<10, requested = nargout; end
    grow = grow && J>1 && strcmp(objective,'whittle') && numel(orders)>1;
    previous = [];
    n_models = numel(orders);
    param = repmat(struct('a',[],'f',[],'sigma2',[],'c',[],'tau2',[]),1,n_models);
    AIC = zeros(1,n_models);
    state = [];
    if requested>=3
        state = repmat(struct('mean',[],'cov',[],'phase',[]),1,n_models);
    end
    for model=1:n_models
        K = orders(model);
        [a,theta,B,tau,smoothed,nll,previous] = osc_fit_single_order( ...
            Y,fs,K,objective,ss_interval,bins,solver,score_whittle,requested,grow,previous);
        if requested>=3, transform = zeros(2*K); end
        sigma2 = zeros(1,K);
        c = zeros(2*(J-1),K);
        for k=1:K
            pair = 2*k-1:2*k;
            row = B(1,pair);
            amplitude = hypot(row(1),row(2));
            if amplitude==0
                if any(B(:,pair)~=0,'all')
                    error('osc_decomp:PhaseReference', ...
                        'Oscillator %d has zero loading on the first variable. Reorder variables to export the public parameters.',k);
                end
                continue
            end
            direction = row/amplitude;
            rotation = [direction; -direction(2) direction(1)];
            if requested>=3, transform(pair,pair) = amplitude*rotation; end
            if J>1
                loadings = B(2:end,pair)*rotation'/amplitude;
                c(:,k) = reshape(loadings.',[],1);
            end
            sigma2(k) = amplitude^2*(-expm1(2*log(a(k))));
        end
        f = theta(:)'*fs/(2*pi);
        tau2 = tau^2;
        if any(~isfinite([a(:)' f sigma2 c(:).' tau2]))
            error('osc_decomp:PhaseReference','Parameters overflowed. Try a different first variable.');
        end
        param(model).a = a(:)';
        param(model).f = f;
        param(model).sigma2 = sigma2;
        param(model).c = c;
        param(model).tau2 = tau2;
        if requested>=2
            AIC(model) = 2*nll+2*((2*J+1)*K+1);
        end
        if requested>=3
            means = transform*smoothed.mean;
            factors = pagemtimes(transform,smoothed.sqrt_cov);
            state(model).mean = means;
            state(model).cov = pagemtimes(factors,'none',factors,'transpose');
            state(model).phase = atan2(means(2:2:end,:),means(1:2:end,:));
        end
    end
end
