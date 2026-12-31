function [hessian,grad,nll] = whittle_ll_hess(Y,fs,param,frequency_range,ss_interval)
% Observed Hessian of the summed Whittle negative log likelihood.
% Input:
%    Y:               Data (J x T)
%    fs:              Sampling frequency
%    param:           One parameter row in the osc_decomp layout,
%                     [a(1:K), f(1:K) in Hz, sigma2(1:K), loadings for channels 2..J, tau2]
%    frequency_range: As passed to osc_decomp, default = []
%    ss_interval:     As passed to osc_decomp, default = []
% Output:
%    hessian:         Observed Hessian with respect to param
%    grad:            Gradient with respect to param
%    nll:             Whittle negative log likelihood without the constant term.
%                     osc_decomp uses this for AIC only with a restricted
%                     range or a stride greater than one.
%
% Uses the osc_decomp band, stride and endpoint weights, and differentiates
% the analytic score in the original parameter units by finite differences.
% With theta = 2*pi*f/fs and h_k = H(:,2k-1) - 1i*H(:,2k) (H(1,:) holds the
% phase reference [1 0] for each oscillator), the spectral matrix is
%     S(w) = sum_k (sigma2_k/2)*(h_k*h_k'/d1_k + conj(h_k)*h_k.'/d2_k) + tau2*I,
%     d1 = (1-a)^2 + 4*a*sin((w-theta)/2)^2,   d2 = same with w+theta.
    if nargin < 4
        frequency_range = [];
    end
    if nargin < 5
        ss_interval = [];
    end
    validateattributes(Y,{'numeric'},{'2d','real','finite','nonempty'});
    validateattributes(fs,{'numeric'},{'scalar','real','finite','positive'});
    fs = double(fs);
    validateattributes(param,{'numeric'},{'vector','real','finite'});
    [J,T] = size(Y);
    [bins,~,ss_interval] = oscutil.osc_frequency_bins(T,fs,frequency_range,ss_interval,'whittle');
    bins = bins(1:ss_interval:end) - 1;
    omega = 2*pi*bins(:)/T;
    weights = ones(size(omega));
    weights(bins==0 | 2*bins==T) = 0.5;
    Z = fft(double(Y),[],2)/sqrt(T);
    Z = Z(:,bins+1);
    param = double(param(:));
    K = (numel(param)-1)/(2*J+1);
    if K < 1 || K ~= floor(K)
        error('osc_decomp:ParameterSize','Expected one parameter row for a single fitted order.');
    end
    a = param(1:K);
    b = param(2*K+(1:K));
    if any(a <= 0 | a >= 1) || any(b < 0) || param(end) < 0
        error('osc_decomp:ParameterDomain','Damping must be in (0,1) and variances must be nonnegative.');
    end
    [nll,grad] = score(param);

    % Central differences of the analytic score. Scale frequency steps to each
    % peak width, including sub-bin peaks.
    width = 1 - a;
    variance_scale = max([b; param(end); realmin]);
    step = eps^(1/3)*[width; width*fs/(2*pi); max(b,sqrt(eps)*variance_scale); ...
        max(1,abs(param(3*K+1:end-1))); variance_scale];
    step = max(step,8*eps(abs(param)));
    hessian = zeros(numel(param));
    for j=1:numel(param)
        param_plus = param;
        param_plus(j) = param(j) + step(j);
        [~,grad_plus] = score(param_plus);
        if (j == numel(param) || (j > 2*K && j <= 3*K)) && param(j) < step(j)
            % At a variance boundary, use a second-order right derivative.
            param_plus(j) = param(j) + 2*step(j);
            [~,grad_plus2] = score(param_plus);
            hessian(:,j) = (-3*grad + 4*grad_plus - grad_plus2)/(2*step(j));
        else
            param_minus = param;
            param_minus(j) = param(j) - step(j);
            [~,grad_minus] = score(param_minus);
            hessian(:,j) = (grad_plus - grad_minus)/(param_plus(j) - param_minus(j));
        end
    end
    hessian = (hessian + hessian')/2;

    function [value,g] = score(v)
        % Whittle negative log likelihood and its gradient at parameter vector v.
        rho = v(1:K).';
        theta = v(K+(1:K)).'*(2*pi/fs);
        variance = v(2*K+(1:K)).';
        noise = v(end);
        minus_angle = omega - theta;
        plus_angle = omega + theta;
        s1 = sin(minus_angle/2).^2;
        s2 = sin(plus_angle/2).^2;
        d1 = (1-rho).^2 + 4*rho.*s1;
        d2 = (1-rho).^2 + 4*rho.*s2;
        peak1 = (variance/2)./d1;
        peak2 = (variance/2)./d2;
        if J == 1
            S = sum(peak1+peak2,2) + noise;
            if any(S <= 0)
                value = Inf;
                g = nan(size(v));
                return
            end
            periodogram = abs(Z(:)).^2;
            value = sum(weights.*(log(S) + periodogram./S));
            % sm and sp are d(value)/d(peak1) and d(value)/d(peak2) per bin.
            sm = weights.*(1 - periodogram./S)./S;
            sp = sm;
            grad_mix = [];
            grad_noise = sum(sm);
        else
            % S = sum of the forward and reflected peaks and white noise.
            H = oscutil.osc_observation_matrix(v(3*K+1:end-1),J,K);
            h = H(:,1:2:end) - 1i*H(:,2:2:end);
            basis = reshape(h,J,1,K).*reshape(conj(h),1,J,K);
            basis = reshape(basis,J*J,K);
            spectra = reshape(basis*peak1.' + conj(basis)*peak2.',J,J,[]) + noise*eye(J);
            % matrix_score(:,:,m) = weight_m*(inv(S_m) - inv(S_m)*z_m*z_m'*inv(S_m)).
            matrix_score = zeros(size(spectra),'like',spectra);
            value = 0;
            for m=1:numel(weights)
                [R,flag] = chol(spectra(:,:,m));
                if flag
                    value = Inf;
                    g = nan(size(v));
                    return
                end
                z = R'\Z(:,m);
                u = R\z;
                value = value + weights(m)*(2*sum(log(real(diag(R)))) + real(z'*z));
                matrix_score(:,:,m) = weights(m)*((R\(R'\eye(J))) - u*u');
            end
            sm = zeros(size(peak1));
            sp = sm;
            grad_mix = zeros(2*(J-1),K);
            for k=1:K
                left = reshape(pagemtimes(matrix_score,h(:,k)),J,[]);
                right = reshape(pagemtimes(matrix_score,conj(h(:,k))),J,[]);
                sm(:,k) = real(h(:,k)'*left).';
                sp(:,k) = real(h(:,k).'*right).';
                u = left(2:end,:)*peak1(:,k);
                v2 = right(2:end,:)*peak2(:,k);
                grad_mix(1:2:end,k) = 2*real(u + v2);
                grad_mix(2:2:end,k) = 2*imag(v2 - u);
            end
            grad_noise = real(trace(sum(matrix_score,3)));
        end
        % Chain rule through peak = (sigma2/2)/d.
        g1 = sm.*peak1./d1;
        g2 = sp.*peak2./d2;
        grad_rho = 2*sum(g1.*((1-rho) - 2*s1) + g2.*((1-rho) - 2*s2),1);
        grad_freq = (4*pi/fs)*rho.*sum(g1.*sin(minus_angle) - g2.*sin(plus_angle),1);
        grad_variance = sum(sm./d1 + sp./d2,1)/2;
        g = [grad_rho.'; grad_freq.'; grad_variance.'; grad_mix(:); grad_noise];
    end
end
