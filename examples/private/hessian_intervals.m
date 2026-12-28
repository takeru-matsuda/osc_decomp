function ci = hessian_intervals(Y,fs,param,objective,frequency_range,ss_interval)
% Marginal 95% Wald intervals at the selected fit, using the fitted likelihood.
% Input:
%    Y:               Data (J x T)
%    fs:              Sampling frequency
%    param:           One parameter row of the selected model from osc_decomp
%    objective:       'whittle' or 'kalman', as used in the fit
%    frequency_range: As used in the fit, default = []
%    ss_interval:     As used in the fit, default = []
% Output:
%    ci:              Struct with frequency and period intervals (K x 2) and, for
%                     two channels, phase differences and time lags with intervals.
%                     ci.note explains conditional or unavailable intervals.
    if nargin<5
        frequency_range = [];
    end
    if nargin<6
        ss_interval = [];
    end
    [J,T] = size(Y);
    param = param(:);
    K = (numel(param)-1)/(2*J+1);
    freq_idx = K+(1:K);
    f = param(freq_idx);
    if strcmpi(objective,'kalman')
        oscutil.osc_frequency_bins(T,fs,frequency_range,ss_interval,objective);
        [H,g] = oscutil.kalman_ll_hess(Y,fs,param.');
    else
        [H,g] = oscutil.whittle_ll_hess(Y,fs,param,frequency_range,ss_interval);
    end

    ci.note = '';
    free = true(size(param));
    % The constrained minimum can have a vanishing noise variance and a positive
    % noise score. Measure its distance to zero in local curvature units.
    ci.fixed_noise = H(end,end)>0 && g(end)>0 && param(end)*sqrt(H(end,end))<=eps^(1/3);
    if ci.fixed_noise
        free(end) = false;
        ci.note = '(Intervals are conditional on the near-zero observation noise variance held at its fitted value.)';
    end
    [C,info] = oscutil.osc_hessian_covariance(H(free,free));
    ci.frequency = nan(K,2);
    ci.period = nan(K,2);
    ci.phase_estimate = nan(K,1);
    ci.lag_estimate = nan(K,1);
    ci.phase = nan(K,2);
    ci.lag = nan(K,2);
    if J==2
        loadings = reshape(param(3*K+1:end-1),2,K);
        radius = hypot(loadings(1,:),loadings(2,:)).';
        resolved = radius>0;
        ci.phase_estimate(resolved) = atan2(loadings(2,resolved),loadings(1,resolved));
        lag_defined = resolved & f>0;
        ci.lag_estimate(lag_defined) = ci.phase_estimate(lag_defined)./(2*pi*f(lag_defined));
    end
    % An oscillator at a frequency or damping bound has no regular two-sided
    % quadratic approximation. These are the bounds used by the fit.
    bounds = oscutil.osc_fit_bounds();
    theta = f*2*pi/fs;
    decay = -log(param(1:K));
    at_bound = theta<=bounds.MinFrequency*(1+sqrt(eps)) | theta>=pi-bounds.MinFrequency*(1+sqrt(eps)) | ...
        decay<=bounds.MinDecay*(1+sqrt(eps)) | decay>=bounds.MaxDecay*(1-sqrt(eps));
    if any(at_bound) || any(param(2*K+(1:K))<=0)
        info.valid = false;
        info.reason = 'an oscillator parameter is on its fitting boundary';
    end
    if ~info.valid
        ci.note = ['Hessian confidence intervals unavailable: ' info.reason '.'];
        return
    end
    z = sqrt(2)*erfinv(0.95);
    se = sqrt(diag(C(freq_idx,freq_idx)));
    ci.frequency = [max(0,f-z*se),min(fs/2,f+z*se)];
    ci.period = 1./ci.frequency(:,[2 1]);
    if J~=2
        return;
    end

    for k=find(resolved).'
        pair = 3*K+2*k+[-1 0];
        angle = ci.phase_estimate(k);
        d_angle = [-loadings(2,k),loadings(1,k)]/radius(k)^2;
        half = z*sqrt(d_angle*C(pair,pair)*d_angle');
        if half>=pi
            ci.phase(k,:) = [0 2*pi];
            continue
        end
        ci.phase(k,:) = angle+[-half half];
        if ci.frequency(k,1)==0
            continue;
        end
        % Lag = angle/(2*pi*f). Propagate the frequency-loading covariances too.
        idx = [freq_idx(k),pair];
        d_lag = [-angle/f(k),d_angle]/(2*pi*f(k));
        half = z*sqrt(d_lag*C(idx,idx)*d_lag');
        ci.lag(k,:) = ci.lag_estimate(k)+[-half half];
    end
end
