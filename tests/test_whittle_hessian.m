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
        c = 0.4*randn(2*(J-1),K);
        x = [0.85;0.74;7.3;14.2;0.8;0.5;c(:);0.3];
        if J==1 % Also exercise the right derivative at zero.
            x(end) = 0;
        end
        band = [0 fs/2];
        ss_interval = 2;
        model = struct('a',x(1:K).','f',x(K+(1:K)).', ...
            'sigma2',x(2*K+(1:K)).','c',c,'tau2',x(end));
        [H,g,nll] = oscutil.whittle_ll_hess(Y,fs,model,band,ss_interval);
        reference = @(v) transfer_nll(Y,fs,v,band,ss_interval);
        base = reference(x);
        tol = 1e-7*max(1,abs(base));
        assert(abs(nll-base)<tol && all(isfinite(H(:))));
        for j=1:numel(x)
            direction = zeros(size(x));
            direction(j) = 1;
            step = 1e-5;
            expected = (reference(x+step*direction)-reference(x-step*direction))/(2*step);
            assert(abs(g(j)-expected)<2e-6*max(1,abs(expected)));
        end
        for j=1:4
            direction = randn(size(x));
            direction = direction/norm(direction);
            step = 1e-4;
            expected = (reference(x+step*direction)-2*base+reference(x-step*direction))/step^2;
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

function value = transfer_nll(Y,fs,x,band,ss_interval)
    [J,T] = size(Y);
    K = (numel(x)-1)/(2*J+1);
    % Build the reference directly from the packed parameter vector.
    H = zeros(J,2*K);
    H(1,1:2:end) = 1;
    if J>1
        for k=1:K
            offset = 3*K+2*(J-1)*(k-1);
            H(2:end,2*k-1:2*k) = reshape(x(offset+(1:2*(J-1))),2,J-1).';
        end
    end
    Z = fft(Y,[],2)/sqrt(T);
    bins = 0:floor(T/2);
    bins = bins(bins*fs/T>=band(1) & bins*fs/T<=band(2));
    value = 0;
    for b=bins(1:ss_interval:end)
        S = x(end)*eye(J);
        for k=1:K
            theta = 2*pi*x(K+k)/fs;
            F = x(k)*[cos(theta) -sin(theta);sin(theta) cos(theta)];
            G = H(:,2*k-1:2*k)/(eye(2)-F*exp(-2i*pi*b/T));
            S = S+x(2*K+k)*(G*G');
        end
        R = chol((S+S')/2);
        z = R'\Z(:,b+1);
        w = 1-0.5*(b==0 || 2*b==T);
        value = value+w*(2*sum(log(real(diag(R))))+real(z'*z));
    end
end
