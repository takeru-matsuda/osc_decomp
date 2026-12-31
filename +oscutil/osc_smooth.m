function [state_mean,state_cov] = osc_smooth(Y,fs,param)
% OSC_SMOOTH Smooth one model given a scalar parameter struct, e.g. param(K).
    fs = double(fs);
    [J,T] = size(Y);
    [a,f,sigma2,c,tau2] = oscutil.osc_unpack_param(param,J);
    K = numel(a);
    theta = f/fs*2*pi;
    F = zeros(2*K,2*K);
    Q = zeros(2*K,2*K);
    for k=1:K
        F(2*k-1:2*k,2*k-1:2*k) = a(k)*[cos(theta(k)) -sin(theta(k)); sin(theta(k)) cos(theta(k))];
        Q(2*k-1:2*k,2*k-1:2*k) = sigma2(k)*eye(2);
    end
    H = oscutil.osc_observation_matrix(c,J,K);
    R = tau2*eye(J);

    x_pred1 = zeros(2*K,T);
    x_filt = zeros(2*K,T);
    state_mean = zeros(2*K,T);
    V_pred1 = zeros(2*K,2*K,T);
    V_filt = zeros(2*K,2*K,T);
    state_cov = zeros(2*K,2*K,T);

    x_pred1(:,1) = zeros(2*K,1);
    for k=1:K
        V_pred1(2*k-1:2*k,2*k-1:2*k,1) = sigma2(k)/(1-a(k)^2)*eye(2);
    end
    for t=1:T
        V_p_t = V_pred1(:,:,t);
        V_p_t = (V_p_t + V_p_t') / 2;
        innovation_cov = H*V_p_t*H' + R;
        innovation_cov = (innovation_cov + innovation_cov') / 2;
        if rcond(innovation_cov) < 1e-12
            innovation_cov = innovation_cov + 1e-9 * eye(size(innovation_cov));
        end
        kalman_gain = (innovation_cov \ (H * V_p_t))';
        x_filt(:,t) = x_pred1(:,t) + kalman_gain * (Y(:,t) - H*x_pred1(:,t));
        I_minus_KH = eye(2*K) - kalman_gain * H;
        V_f_t = I_minus_KH * V_p_t * I_minus_KH' + kalman_gain * R * kalman_gain';
        V_f_t = (V_f_t + V_f_t') / 2;
        V_filt(:,:,t) = V_f_t;
        if t == T
            break
        end
        x_pred1(:,t+1) = F*x_filt(:,t);
        V_pred1(:,:,t+1) = F*V_filt(:,:,t)*F'+Q;
    end

    state_mean(:,T) = x_filt(:,T);
    state_cov(:,:,T) = V_filt(:,:,T);
    for t=T-1:-1:1
        V_p = V_pred1(:,:,t+1);
        V_p = (V_p + V_p') / 2;
        if rcond(V_p) < 1e-12 || isnan(rcond(V_p))
            V_p = V_p + 1e-9 * eye(size(V_p));
        end
        J_t = (V_p \ (F * V_filt(:,:,t)'))';
        state_mean(:,t) = x_filt(:,t) + J_t * (state_mean(:,t+1) - x_pred1(:,t+1));
        state_cov(:,:,t) = V_filt(:,:,t) + J_t * (state_cov(:,:,t+1) - V_p) * J_t';
        state_cov(:,:,t) = (state_cov(:,:,t) + state_cov(:,:,t)') / 2;
    end
end
