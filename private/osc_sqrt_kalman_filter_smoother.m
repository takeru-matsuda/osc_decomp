function [nll,out] = osc_sqrt_kalman_filter_smoother(Y,a,theta,B,tau)
% Filter the oscillators and smooth their conditional states and components.
% Input:
%    Y, a, theta, B, tau: As in osc_sqrt_kalman_filter
% Output:
%    nll:           Exact negative log likelihood
%    out:           Struct with smoothed means (mean), covariance factors (sqrt_cov),
%                   filtered means (filtered_mean), per-oscillator components
%                   (components, J x T x K) and their sum (reconstruction)
%
% A square-root Rauch-Tung-Striebel smoother: each step factors the joint
% covariance of (x_{t+1}, x_t) given y_1..y_t to obtain the smoother gain
% and the conditional covariance factor without forming covariances.
    if nargout < 2
        nll = osc_sqrt_kalman_filter(Y,a,theta,B,tau);
        return
    end
    [nll,mf,Lf,F,Qs] = osc_sqrt_kalman_filter(Y,a,theta,B,tau);
    [J,T] = size(Y);
    K = numel(a);
    n = 2*K;
    ms = mf;
    Ls = Lf;
    for t=T-1:-1:1
        L = Lf(:,:,t);
        [~,R] = qr([F*L, Qs; L, zeros(n)]',0);
        joint = R';
        L_next = joint(1:n,1:n);
        L_cross = joint(n+1:end,1:n);
        L_cond = joint(n+1:end,n+1:end);
        gain = L_cross/L_next;
        ms(:,t) = mf(:,t) + gain*(ms(:,t+1) - F*mf(:,t));
        [~,R] = qr([L_cond, gain*Ls(:,:,t+1)]',0);
        Ls(:,:,t) = R';
    end
    out.mean = ms;
    out.sqrt_cov = Ls;
    out.filtered_mean = mf;
    out.components = zeros(J,T,K);
    for k=1:K
        j = 2*k-1:2*k;
        out.components(:,:,k) = B(:,j)*ms(j,:);
    end
    out.reconstruction = sum(out.components,3);
end
