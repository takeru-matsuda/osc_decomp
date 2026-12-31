function [nll,mf,Lf,F,Qs] = osc_sqrt_kalman_filter(Y,a,theta,B,tau)
% Exact negative log likelihood, with optional filtered means and covariance factors.
% Input:
%    Y:             Data (J x T)
%    a:             Damping factors (K x 1)
%    theta:         Frequencies in radians per sample (K x 1)
%    B:             Loadings (J x 2K)
%    tau:           Observation noise standard deviation
% Output:
%    nll:           Exact negative log likelihood
%    mf:            Filtered state means (2K x T)
%    Lf:            Filtered covariance factors, P = Lf*Lf' (2K x 2K x T)
%    F, Qs:         Transition matrix and innovation factor (2K x 2K)
%
% State x_t = F*x_{t-1} + Qs*e_t with F = blkdiag(a_k*R(theta_k)) and
% Qs = blkdiag(sqrt(1-a_k^2)*I); observation y_t = B*x_t + tau*w_t.
% The filter starts from the stationary distribution x_1 ~ N(0,I) and
% propagates covariance square roots L (P = L*L') by QR factorization.
    [J,T] = size(Y);
    K = numel(a);
    n = 2*K;
    if any(a <= 0 | a >= 1) || ~(isfinite(tau) && tau > 0)
        error('osc_decomp:Domain','Damping factors must lie in (0,1) and the noise scale must be finite and positive.');
    end
    F = zeros(n);
    Qs = zeros(n);
    for k=1:K
        j = 2*k-1:2*k;
        c = cos(theta(k));
        s = sin(theta(k));
        F(j,j) = a(k)*[c,-s; s,c];
        Qs(j,j) = sqrt(-expm1(2*log(a(k))))*eye(2);
    end
    state_mean = zeros(n,1);
    L = eye(n);
    nll = 0;
    if nargout > 1
        mf = zeros(n,T);
        Lf = zeros(n,n,T);
    end
    for t=1:T
        % Joint (observation, state) covariance factor; Schur complement is
        % obtained as a block of the triangular factor, without subtraction.
        A = [tau*eye(J), B*L; zeros(n,J), L];
        [~,R] = qr(A',0);
        joint = R';
        Ly = joint(1:J,1:J);
        Lxy = joint(J+1:end,1:J);
        L_post = joint(J+1:end,J+1:end);
        z = Ly\(Y(:,t) - B*state_mean);
        nll = nll + sum(log(abs(diag(Ly)))) + 0.5*(z'*z + J*log(2*pi));
        state_mean = state_mean + Lxy*z;
        if nargout > 1
            mf(:,t) = state_mean;
            Lf(:,:,t) = L_post;
        end
        if t < T
            state_mean = F*state_mean;
            [~,R] = qr([F*L_post, Qs]',0);
            L = R';
        end
    end
    if ~isfinite(nll)
        error('osc_decomp:Nonfinite','The exact (Kalman) likelihood is not finite at a trial point.');
    end
end
