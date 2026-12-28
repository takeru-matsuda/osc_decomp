function test_whittle_hessian
% Directional derivatives of a separate transfer-matrix likelihood.
    previous = rng;
    cleanup = onCleanup(@() rng(previous));
    rng(32);
    fs = 64;
    K = 2;
    for J=1:3
        T = 65-mod(J,2);
        Y = randn(J,T);
        mix = 0.4*randn(2*(J-1)*K,1);
        param = [0.85;0.74;7.3;14.2;0.8;0.5;mix;0.3];
        if J==1 % Also exercise the right derivative at zero.
            param(end) = 0;
        end
        band = [0 fs/2];
        ss_interval = 2;
        [H,g,nll] = oscutil.whittle_ll_hess(Y,fs,param,band,ss_interval);
        reference = @(v) transfer_nll(Y,fs,v,band,ss_interval);
        base = reference(param);
        tol = 1e-7*max(1,abs(base));
        assert(abs(nll-base)<tol && all(isfinite(H(:))));
        for j=1:numel(param)
            direction = zeros(size(param));
            direction(j) = 1;
            step = 1e-5;
            expected = (reference(param+step*direction)-reference(param-step*direction))/(2*step);
            assert(abs(g(j)-expected)<2e-6*max(1,abs(expected)));
        end
        for j=1:4
            direction = randn(size(param));
            direction = direction/norm(direction);
            step = 1e-4;
            expected = (reference(param+step*direction)-2*base+reference(param-step*direction))/step^2;
            assert(abs(direction'*H*direction-expected)<2e-4*max(1,abs(expected)));
        end
    end
    % Inversion and conditioning must be independent of parameter units.
    D = diag([1e-9 1e6]);
    A = [3 .2;.2 1];
    [C,info] = oscutil.osc_hessian_covariance(D*A*D);
    assert(info.valid && norm(D*C*D-A\eye(2),'fro')<1e-12);
    for bad={[1 2;2 1],[1 1;1 1],[1 NaN;NaN 1]}
        [C,info] = oscutil.osc_hessian_covariance(bad{1});
        assert(isempty(C) && ~info.valid);
    end
    disp('PASS: observed Whittle Hessian and score, band and stride weights, and information inversion.');
end

function value = transfer_nll(Y,fs,param,band,ss_interval)
    [J,T] = size(Y);
    K = (numel(param)-1)/(2*J+1);
    H = oscutil.osc_observation_matrix(param(3*K+1:end-1),J,K);
    Z = fft(Y,[],2)/sqrt(T);
    bins = 0:floor(T/2);
    bins = bins(bins*fs/T>=band(1) & bins*fs/T<=band(2));
    value = 0;
    for b=bins(1:ss_interval:end)
        S = param(end)*eye(J);
        for k=1:K
            theta = 2*pi*param(K+k)/fs;
            F = param(k)*[cos(theta) -sin(theta);sin(theta) cos(theta)];
            G = H(:,2*k-1:2*k)/(eye(2)-F*exp(-2i*pi*b/T));
            S = S+param(2*K+k)*(G*G');
        end
        R = chol((S+S')/2);
        z = R'\Z(:,b+1);
        w = 1-0.5*(b==0 || 2*b==T);
        value = value+w*(2*sum(log(real(diag(R))))+real(z'*z));
    end
end
