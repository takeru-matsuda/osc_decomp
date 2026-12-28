function test_kalman_gradient
% Check the exact likelihood and its optimizer-coordinate derivatives.
    folder = pwd;
    state = rng;
    cleanup = onCleanup(@() restore_state(folder,state));
    cd(fullfile(fileparts(fileparts(mfilename('fullpath'))),'private'));
    rng(194);
    Y = randn(3,64);
    check_gradient(Y(1,:),0.3,true);
    check_gradient(randn(1,310),0.3,false);
    check_gradient(Y,0.3,false);
    % Loading coordinates of very different sizes and almost common-mode data.
    shared = Y(1,:)+3e-5*Y;
    check_gradient(shared,1e-4,false);
    check_small_noise(Y(1,:));
    disp('PASS: scalar and multichannel Kalman gradients, including nearly dependent channels.');
end

function check_gradient(Y,tau,short_scalar)
    [J,T] = size(Y);
    K = 2;
    [x,ctx] = osc_initialize_from_spectrum(Y,K,oscutil.osc_fit_bounds(),1:(floor(T/2)+1));
    x(1:K) = log([0.09;0.16]);
    x(K+(1:K)) = [0.43;1.36];
    x(2*K+1) = log(tau);
    [val,grad] = osc_kalman_objective(x,ctx,Y);
    assert(isequal(val,osc_kalman_objective(x,ctx,Y)));
    if short_scalar
        ctx.lags = (0:T-1)';
        ctx.lag_index = reshape(abs(ctx.lags-ctx.lags')+1,[],1);
        [dense,scalar_grad] = osc_kalman_objective(x,ctx,Y);
        assert(isequal(dense,val) && norm(scalar_grad-grad,inf)<1e-9*(1+norm(grad,inf)));
        grad = scalar_grad;
    end
    for j=1:numel(x)
        h = 1e-5*max(1,abs(x(j)));
        dx = zeros(size(x));
        dx(j) = h;
        fd = (osc_kalman_objective(x+dx,ctx,Y)-osc_kalman_objective(x-dx,ctx,Y))/(2*h);
        assert(abs(fd-grad(j))<2e-5*(1+abs(fd)), ...
            'Gradient mismatch: channels=%d T=%d parameter=%d analytic=%g difference=%g.',J,T,j,grad(j),fd);
    end
    % Independent joint Gaussian likelihood for the well-conditioned test cases.
    if tau>=0.3
        [a,theta,B] = osc_decode_fit_parameters(x,ctx);
        F = zeros(2*K);
        for k=1:K
            j = 2*k-1:2*k;
            F(j,j) = a(k)*[cos(theta(k)) -sin(theta(k));sin(theta(k)) cos(theta(k))];
        end
        S = zeros(J*T);
        power = eye(2*K);
        for lag=0:T-1
            block = B*power*B';
            if lag==0
                block = block+tau^2*eye(J);
            end
            for t=1:T-lag
                i = (t-1)*J+(1:J);
                j = i+lag*J;
                S(j,i) = block;
                S(i,j) = block';
            end
            power = F*power;
        end
        R = chol(S);
        z = R'\Y(:);
        exact = (sum(log(diag(R)))+(z'*z+J*T*log(2*pi))/2)/T;
        assert(abs(exact-val)<1e-10*(1+abs(val)));
    end
end

function check_small_noise(y)
% An independent channel with zero loadings contributes an exactly known
% log-noise score, even when its variance is far below the signal variance.
    T = numel(y);
    ctx = struct('K',1,'T',T,'J',1,'map',1,'free',logical([1 0]));
    tau = 1e-9;
    x = [log(0.08);0.7;log(tau);1];
    [v,g] = osc_kalman_objective(x,ctx,y);
    ctx.J = 2;
    ctx.map = eye(2);
    ctx.free = logical([1 0;1 1]);
    [v2,g2] = osc_kalman_objective([x;0;0],ctx,[y;zeros(1,T)]);
    assert(abs(v2-v-log(tau)-0.5*log(2*pi))<1e-10);
    assert(norm(g2-[g(1:2);g(3)+1;g(4);0;0],inf)<1e-7);

    % A nearly undamped scalar oscillator can have a poorly conditioned dense
    % covariance. Its short-record score must still agree with the QR recursion.
    ctx.J = 1;
    ctx.map = 1;
    ctx.free = logical([1 0]);
    x(1) = log(1e-7);
    [v,g] = osc_kalman_objective(x,ctx,y);
    ctx.lags = (0:T-1)';
    ctx.lag_index = reshape(abs(ctx.lags-ctx.lags')+1,[],1);
    [short,short_grad] = osc_kalman_objective(x,ctx,y);
    assert(short==v && norm(g-short_grad,inf)<1e-7*(1+norm(g,inf)));
end

function restore_state(folder,state)
    cd(folder);
    rng(state);
end
