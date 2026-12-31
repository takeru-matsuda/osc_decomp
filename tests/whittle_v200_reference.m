function [value,grad] = whittle_v200_reference(x,ctx)
% Evaluate the weighted Whittle objective and its optional analytic gradient by QR factorization.
% Input:
%    x:             Optimizer vector (see osc_decode_fit_parameters)
%    ctx:           Fitting context with the fitted Fourier coefficients ctx.Z,
%                   angular frequencies ctx.omega and weights ctx.weights
% Output:
%    value:         Weighted Whittle negative log likelihood divided by T
%    grad:          Its gradient with respect to x
%
% ctx.Z = fft(globally scaled Y,[],2)/sqrt(T), one-sided. Y is not demeaned.
% No empirical covariance inverse, determinant, clipping, or hidden jitter.
%
% Spectral model:
%   At angular frequency w, the J-by-J spectral matrix is
%       S(w) = G*G' + tau^2*I,
%   with two columns of G per oscillator k,
%       G(:,2k-1) = sqrt(g1/2)*h,   G(:,2k) = sqrt(g2/2)*conj(h),   h = B(:,2k-1) - 1i*B(:,2k).
%   g1 and g2 are the oscillator's normalized power at w-theta and w+theta:
%       g = (1-a^2)/|1 - a*exp(1i*d)|^2 = q/den,   q = 1-a^2,
%       den = (1-a)^2 + 4*a*sin(d/2)^2,            d = w-theta or w+theta.
%   The objective is sum_m weight_m*(log det S_m + z_m'*inv(S_m)*z_m)/T,
%   evaluated through the triangular factor R of [G'; tau*I], so R'*R = S.
%
% Gradient:
%   With W = inv(S) - inv(S)*z*z'*inv(S) and D = 2*W*G, a change dG changes a
%   term by real(sum(conj(D).*dG)). Since dG(:,col) = G(:,col)*d(log g)/2,
%   the decay and frequency derivatives need only d(log g).
    [a,theta,B,tau,decay] = osc_decode_fit_parameters(x,ctx);
    J = ctx.J;
    K = ctx.K;
    M = numel(ctx.omega);
    value = 0;
    grad = zeros(size(x));
    grad_B = zeros(size(B));
    for m=1:M
        G = complex(zeros(J,2*K));
        amp = zeros(2,K); % sqrt(g/2) for the two columns of each oscillator
        dg = zeros(2,K); % d(log g)/d(log decay)
        dt = zeros(2,K); % d(log g)/d(theta)
        for k=1:K
            q = -expm1(-2*decay(k));
            om = -expm1(-decay(k));
            delta = [ctx.omega(m)-theta(k), ctx.omega(m)+theta(k)];
            s = sin(delta/2).^2;
            den = om^2 + 4*a(k)*s;
            g = q./den;
            amp(:,k) = sqrt(g/2);
            h = B(:,2*k-1) - 1i*B(:,2*k);
            G(:,2*k-1) = amp(1,k)*h;
            G(:,2*k) = amp(2,k)*conj(h);
            dg(:,k) = decay(k)*(2*a(k)^2/q - (2*a(k)*om - 4*a(k)*s)./den);
            dt(:,k) = [1,-1].*2*a(k).*sin(delta)./den;
        end
        [~,R] = qr([G'; tau*eye(J)],0);
        z = ctx.Z(:,m);
        white = R'\z;
        wt = ctx.weights(m)/ctx.T;
        value = value + wt*(2*sum(log(abs(diag(R)))) + real(white'*white));
        if nargout < 2
            continue
        end
        inv_S_z = R\white; % inv(S)*z
        inv_S_G = R\(R'\G); % inv(S)*G
        D = 2*(inv_S_G - inv_S_z*(inv_S_z'*G));
        for k=1:K
            cols = 2*k-1:2*k;
            inner = real(sum(conj(D(:,cols)).*G(:,cols),1));
            grad(k) = grad(k) + wt*sum(inner.*dg(:,k)')/2;
            grad(K+k) = grad(K+k) + wt*sum(inner.*dt(:,k)')/2;
            % h = B1 - 1i*B2 enters column 2k-1 directly and column 2k conjugated.
            c = amp(:,k);
            grad_B(:,cols(1)) = grad_B(:,cols(1)) + wt*real(c(1)*D(:,cols(1)) + c(2)*D(:,cols(2)));
            grad_B(:,cols(2)) = grad_B(:,cols(2)) + wt*(-c(1)*imag(D(:,cols(1))) + c(2)*imag(D(:,cols(2))));
        end
        % d/d(log tau): dS = 2*tau^2*I, and trace(inv(S)) = ||inv(R)||_F^2.
        Ri = R\eye(J);
        grad(2*K+1) = grad(2*K+1) + wt*2*tau^2*(sum(abs(Ri(:)).^2) - real(inv_S_z'*inv_S_z));
    end
    if nargout > 1
        grad_C = ctx.map'*grad_B;
        grad(2*K+2:end) = grad_C(ctx.free);
    end
    if ~isfinite(value) || (nargout > 1 && any(~isfinite(grad)))
        error('osc_decomp:Nonfinite','The Whittle likelihood or its gradient is not finite at a trial point.');
    end
end
