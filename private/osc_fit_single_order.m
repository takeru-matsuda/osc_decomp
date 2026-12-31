function [a,theta,B,tau,state,score,next] = osc_fit_single_order(Y,fs,K,objective,ss_interval,bins,solver,score_whittle,requested,grow,previous)
% Fit K oscillators under the selected likelihood and smooth their states.
% Input:
%    Y:             Data (J x T)
%    fs:            Sampling frequency (double)
%    K:             Number of oscillators (integer)
%    objective:     'whittle' or 'kalman'
%    ss_interval:   Fourier-bin stride for Whittle (integer)
%    bins:          One-based Fourier indices in the frequency range
%    solver:        'fmincon' or 'fminunc'
%    score_whittle: Use fitted-bin Whittle scores for restricted bands or strides
%    requested:     Number of outputs requested from osc_decomp
%    grow:          Whether to screen a proposal from the preceding order
%    previous:      Previous fit in normalized coordinates, or []
% Output:
%    a:             Damping factors in ascending frequency order (K x 1)
%    theta:         Frequencies in radians per sample (K x 1)
%    B:             Loadings in data units (J x 2K)
%    tau:           Observation noise standard deviation in data units
%    state:         Smoother output for the RMS-normalized data
%                   (see osc_sqrt_kalman_filter_smoother)
%    score:         Negative log likelihood for order selection, or [] if unused
%    next:          Fit in normalized coordinates for optional growth
    if nargin<10, grow = false; end
    if nargin<11, previous = []; end
    next = [];
    state = [];
    [J,T] = size(Y);
    if ~any(strcmpi(objective,{'whittle','kalman'}))
        error('osc_decomp:Objective','Expected whittle or kalman.');
    end
    validateattributes(Y,{'numeric'},{'real','2d','finite','nonempty'});
    validateattributes(fs,{'numeric'},{'scalar','real','finite','positive'});
    if T < max(32,J)
        error('osc_decomp:Length','osc_decomp needs at least max(32, number of channels) samples per channel.');
    end
    % Public OSC-DECOMP assumes zero observation mean. Scale every channel equally.
    scale = norm(double(Y),'fro')/sqrt(numel(Y));
    if scale==0
        error('osc_decomp:ZeroSignal','Y is identically zero; osc_decomp needs a nonzero signal.');
    end
    Yn = double(Y)/scale;
    [x0,full,lb,ub] = osc_initialize_from_spectrum(Yn,K,oscutil.osc_fit_bounds(),bins);
    ctx = full;
    ctx.Z = full.Z(:,1:ss_interval:end);
    ctx.omega = full.omega(1:ss_interval:end);
    ctx.weights = full.weights(1:ss_interval:end);
    is_whittle = strcmpi(objective,'whittle');
    if is_whittle
        % Normalize by the weights actually used, independent of the band width.
        normalizer = sum(ctx.weights);
        ctx.weights = ctx.weights * (T/normalizer);
        target = @(x) osc_whittle_objective(x,ctx);
    else
        % Bound dense covariance work for short scalar records. Longer records
        % and multichannel fits differentiate the filter in time order.
        if J==1 && T<=250
            full.lags = (0:T-1)';
            full.lag_index = reshape(abs(full.lags-full.lags')+1,[],1);
        end
        target = @(x) osc_kalman_objective(x,full,Yn);
    end
    best_x = osc_optimize_parameters(target,x0,lb,ub,K,T,solver,is_whittle);
    % Compare starts under the fitting objective, independently of AIC.
    if is_whittle && (grow || (score_whittle && requested>=2))
        best_value = target(best_x);
        if grow && ~isempty(previous)
            try
                [seed,alt] = osc_grow_seed(previous,ctx,lb,ub,ss_interval,normalizer);
                if ~isempty(seed)
                    extra = @(x) osc_whittle_objective(x,alt);
                    trial = osc_optimize_parameters(extra,seed,lb,ub,K,T,solver,true,1);
                    trial_value = extra(trial);
                    if trial_value<best_value
                        best_value = trial_value;
                        best_x = trial;
                        ctx = alt;
                    end
                end
            catch err
                % A numerical failure in the optional start need not discard
                % the ordinary fit. Let other errors propagate.
                if ~any(strcmp(err.identifier,{'osc_decomp:Fit','osc_decomp:Nonfinite'}))
                    rethrow(err);
                end
                warning('osc_decomp:GrowSkipped','K=%d kept the ordinary fit. %s',K,err.message);
            end
        end
    end
    [a,theta,B,tau,decay] = osc_decode_fit_parameters(best_x,ctx);
    if is_whittle && grow
        next = struct('decay',decay,'theta',theta,'B',B,'tau',tau,'value',best_value);
    end
    [theta,order] = sort(theta);
    a = a(order);
    B = B(:,reshape([2*order'-1;2*order'],1,[]));
    % Evaluate the stationary Gaussian likelihood at fixed estimates. The
    % smoother already runs the filter once, so reuse its likelihood.
    if requested>=3
        [exact_nll,state] = osc_sqrt_kalman_filter_smoother(Yn,a,theta,B,tau);
    elseif requested>=2 && ~score_whittle
        exact_nll = osc_sqrt_kalman_filter(Yn,a,theta,B,tau);
    end
    if requested<2
        score = [];
    elseif score_whittle
        % Undo the optimizer's per-bin normalization and restore the data units.
        score = normalizer*(best_value+2*J*log(scale));
    else
        score = exact_nll+J*T*log(scale);
    end
    B = B*scale;
    tau = tau*scale;
end
