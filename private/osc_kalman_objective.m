function [value,grad] = osc_kalman_objective(x,ctx,Y)
% Mean exact negative log likelihood and its analytic optimizer-coordinate gradient.
% Input:
%    x:             Optimizer vector (see osc_decode_fit_parameters)
%    ctx:           Fitting context; ctx.lags and ctx.lag_index select the dense
%                   Toeplitz gradient for short single-channel records
%    Y:             Data divided by its RMS (J x T)
% Output:
%    value:         Exact negative log likelihood divided by T
%    grad:          Its gradient with respect to x
%
% See osc_decode_fit_parameters for the state-space model. Short
% single-channel records use the dense Toeplitz covariance for the gradient;
% otherwise the square-root Kalman filter is differentiated in reverse time.
    [a,theta,B,tau,decay] = osc_decode_fit_parameters(x,ctx);
    if nargout < 2
        value = osc_sqrt_kalman_filter(Y,a,theta,B,tau)/ctx.T;
        return
    end
    if isfield(ctx,'lags')
        grad = scalar_covariance_gradient(ctx,Y,theta,B,tau,decay);
        if ~isempty(grad)
            value = osc_sqrt_kalman_filter(Y,a,theta,B,tau)/ctx.T;
            return
        end
    end
    [nll,mf,Lf,F,Qs] = osc_sqrt_kalman_filter(Y,a,theta,B,tau);
    value = nll/ctx.T;
    [grad_F,grad_Qs,grad_B,grad_tau] = filter_gradient(Y,B,tau,mf,Lf,F,Qs);
    % Chain rule from the transition blocks F_k = a_k R(theta_k) and the
    % innovation factors Qs_k = sqrt(1-a_k^2) I to log(decay_k) and theta_k.
    grad_decay = zeros(ctx.K,1);
    grad_theta = zeros(ctx.K,1);
    for k=1:ctx.K
        j = 2*k-1:2*k;
        block = F(j,j);
        d_angle = [-block(2,:); block(1,:)];
        grad_theta(k) = sum(grad_F(j,j).*d_angle,'all');
        grad_decay(k) = decay(k)*(-sum(grad_F(j,j).*block,'all') ...
            + a(k)^2/Qs(j(1),j(1))*trace(grad_Qs(j,j)));
    end
    grad_C = ctx.map'*grad_B;
    grad_loadings = grad_C(ctx.free);
    grad = [grad_decay; grad_theta; tau*grad_tau; grad_loadings(:)]/ctx.T;
    if any(~isfinite(grad))
        error('osc_decomp:NonfiniteGradient','The Kalman likelihood gradient is not finite at a trial point.');
    end
end

function g = scalar_covariance_gradient(ctx,Y,theta,B,tau,decay)
% The stationary covariance column is a sum of damped cosines plus white noise:
%   c(lag) = sum_k b_k^2*exp(-decay_k*lag)*cos(theta_k*lag) + tau^2*(lag==0).
% Differentiate log(det(S))/2 + y'*inv(S)*y/2 and collect terms by lag.
% With one channel the second loading coordinate is fixed at zero, so only
% B(1,1:2:end) enters.
    lag = ctx.lags;
    b = B(1,1:2:end)';
    env = exp(-lag*decay');
    phi = lag*theta';
    wave = env.*cos(phi);
    column = wave*(b.^2);
    column(1) = column(1) + tau^2;
    [R,flag] = chol(toeplitz(column));
    g = [];
    % Allow for conditioning of R'*R and summation across T lags. Switch
    % to the filter derivative before roundoff dominates the dense score.
    if flag ~= 0 || rcond(R) < (ctx.T*eps)^(1/4)
        return
    end
    z = R'\Y';
    alpha = R\z;
    score = R\(R'\eye(ctx.T)) - alpha*alpha';
    lag_score = accumarray(ctx.lag_index,score(:),[ctx.T,1])/(2*ctx.T);
    g = [-(wave.*lag.*(b.^2.*decay)')'*lag_score; ...
         -(env.*sin(phi).*lag.*(b.^2)')'*lag_score; ...
         2*tau^2*lag_score(1); ...
         (wave.*(2*b*ctx.map)')'*lag_score];
    if any(~isfinite(g))
        g = [];
    end
end

function [grad_F,grad_Qs,grad_B,grad_tau] = filter_gradient(Y,B,tau,mf,Lf,F,Qs)
% Reverse the square-root filter. Replay the two QR factorizations from the
% stored filtered states so the orthogonal matrices need only one time slice.
    [J,T] = size(Y);
    n = size(F,1);
    grad_F = zeros(n);
    grad_Qs = zeros(n);
    grad_B = zeros(J,n);
    grad_tau = 0;
    grad_mean = zeros(n,1);
    grad_factor = zeros(n);
    noise = tau*eye(J);
    zero_block = zeros(n,J);
    obs = 1:J;
    state = J+(1:n);
    for t=T:-1:1
        if t == 1
            predicted_mean = zeros(n,1);
            L = eye(n);
        else
            predicted_mean = F*mf(:,t-1);
            [Q_pred,R] = qr([F*Lf(:,:,t-1), Qs]',0);
            L = R';
        end
        [Q_obs,R] = qr([noise, B*L; zero_block, L]',0);
        joint = R';
        Ly = joint(obs,obs);
        Lxy = joint(state,obs);
        z = Ly\(Y(:,t) - B*predicted_mean);
        grad_error = Ly'\(z + Lxy'*grad_mean);
        grad_joint = [diag(1./diag(Ly)) - grad_error*z', zero_block'; grad_mean*z', grad_factor];
        grad_array = qr_factor_gradient(joint,Q_obs,grad_joint);
        grad_BL = grad_array(obs,state);
        grad_B = grad_B + grad_BL*L' - grad_error*predicted_mean';
        grad_tau = grad_tau + trace(grad_array(obs,obs));
        if t > 1
            grad_prior_mean = grad_mean - B'*grad_error;
            grad_prior_factor = B'*grad_BL + grad_array(state,state);
            grad_prediction = qr_factor_gradient(L,Q_pred,grad_prior_factor);
            grad_FL = grad_prediction(:,1:n);
            grad_F = grad_F + grad_prior_mean*mf(:,t-1)' + grad_FL*Lf(:,:,t-1)';
            grad_Qs = grad_Qs + grad_prediction(:,n+1:end);
            grad_mean = F'*grad_prior_mean;
            grad_factor = F'*grad_FL;
        end
    end
end

function grad_A = qr_factor_gradient(L,Q,grad_L)
% For A' = Q*L', differentiate the triangular factor with its local QR signs.
% The strictly lower triangle contributes to both halves of the symmetric term.
    lower_part = tril(L'*grad_L);
    grad_A = (L'\(lower_part + tril(lower_part,-1)'))*Q';
end
