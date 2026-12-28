function [a,theta,B,tau,state,score] = osc_fit_single_order(Y,fs,K,objective,ss_interval,bins,solver)
% Fit K oscillators under the selected likelihood and smooth their states.
% Input:
%    Y:             Data (J x T)
%    fs:            Sampling frequency (double)
%    K:             Number of oscillators (integer)
%    objective:     'whittle' or 'kalman'
%    ss_interval:   Fourier-bin stride for Whittle (integer)
%    bins:          One-based Fourier indices in the frequency range
%    solver:        'fmincon' or 'fminunc'
% Output:
%    a:             Damping factors in ascending frequency order (K x 1)
%    theta:         Frequencies in radians per sample (K x 1)
%    B:             Loadings in data units (J x 2K)
%    tau:           Observation noise standard deviation in data units
%    state:         Smoother output for the RMS-normalized data
%                   (see osc_sqrt_kalman_filter_smoother)
%    score:         Negative log likelihood in data units (Whittle: fitted bins only)
    [J,T] = size(Y);
    if ~ismember(lower(string(objective)),["whittle","kalman"])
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
        if J==1 && T<=256
            full.lags = (0:T-1)';
            full.lag_index = reshape(abs(full.lags-full.lags')+1,[],1);
        end
        target = @(x) osc_kalman_objective(x,full,Yn);
    end
    best_x = osc_optimize_parameters(target,x0,lb,ub,K,T,solver,is_whittle);
    [a,theta,B,tau] = osc_decode_fit_parameters(best_x,full);
    [theta,order] = sort(theta);
    a = a(order);
    B = B(:,reshape([2*order'-1;2*order'],1,[]));
    [exact_nll,state] = osc_sqrt_kalman_filter_smoother(Yn,a,theta,B,tau);
    if is_whittle
        % Undo the optimizer's per-bin normalization and restore the data units.
        score = normalizer*(target(best_x)+2*J*log(scale));
    else
        score = exact_nll+J*T*log(scale);
    end
    B = B*scale;
    tau = tau*scale;
end
