function [value,grad] = osc_whittle_objective(x,ctx)
% Normalized Whittle negative log likelihood and analytic gradient.
% S = H*diag(v)*H' + tau^2*I. Work in blocks to limit scratch space.
% For gradient calculations W = inv(S)-u*u', u = S \ z.
    [~,theta,B,tau,decay] = osc_decode_fit_parameters(x(:),ctx);
    J = ctx.J;
    K = ctx.K;
    left = 1:2:2*K;
    H = complex(zeros(size(B)));
    H(:,left) = B(:,left)-1i*B(:,left+1);
    H(:,left+1) = conj(H(:,left));
    variance = tau^2;
    want = nargout>1;
    if want
        grad = zeros(numel(x),1);
        grad_H = complex(zeros(size(H)));
    end
    value = 0;
    M = numel(ctx.omega);
    block = max(1,floor(65536/(2*K)));
    for start=1:block:M
        bin = start:min(start+block-1,M);
        wt = reshape(ctx.weights(bin),1,[])/ctx.T;
        Z = ctx.Z(:,bin);
        if want
            [v,gd,gt] = osc_whittle_kernels(ctx.omega(bin),decay,theta);
            eta = zeros(size(v));
            noise = 0;
        else
            v = osc_whittle_kernels(ctx.omega(bin),decay,theta);
        end
        slow = true(1,numel(bin));
        if J==1
            power = abs(H).^2;
            S = variance + power*v;
            q = abs(Z).^2./S;
            value = value + sum(wt.*(log(S)+q));
            if want
                W = wt.*(1-q)./S;
                eta = power.'.*v.*W;
                grad_H = grad_H + 2*H.*(W*v.');
                noise = 2*variance*sum(W);
            end
            slow(:) = false;
        elseif J==2
            % Batched Hermitian 2-by-2 elimination. tr(S)^2/det(S) bounds
            % the condition number. Never divide by a suspect Schur pivot.
            s = variance + abs(H).^2*v;
            c = (H(2,:).*conj(H(1,:)))*v;
            beta = c./s(1,:);
            pivot = s(2,:)-real(conj(c).*beta);
            tr = s(1,:)+s(2,:);
            ok = isfinite(tr) & pivot>0 & tr.^2 <= 2e4*s(1,:).*pivot;
            slow = ~ok;
            if any(ok)
                s1 = s(1,ok);
                p = pivot(ok);
                b = beta(ok);
                z1 = Z(1,ok);
                r = Z(2,ok)-b.*z1;
                q = abs(z1).^2./s1 + abs(r).^2./p;
                w = wt(ok);
                value = value + sum(w.*(log(s1)+log(p)+q));
                if want
                    u2 = r./p;
                    u1 = z1./s1-conj(b).*u2;
                    A = w.*(1./s1+abs(b).^2./p-abs(u1).^2);
                    C = w.*(-b./p-u2.*conj(u1));
                    D = w.*(1./p-abs(u2).^2);
                    h1 = H(1,:).';
                    h2 = H(2,:).';
                    P = (h1.*A+h2.*conj(C)).*v(:,ok);
                    Q = (h1.*C+h2.*D).*v(:,ok);
                    eta(:,ok) = real(conj(h1).*P+conj(h2).*Q);
                    grad_H = grad_H + 2*[sum(P,2).';sum(Q,2).'];
                    noise = 2*variance*sum(A+D);
                end
            end
        end
        if any(slow)
            I = eye(J);
            for m=find(slow)
                amp = sqrt(v(:,m)).';
                G = H.*amp;
                % The trace of the signal part bounds its largest eigenvalue.
                use_qr = true;
                if J>2 && sum(abs(G(:)).^2) <= (2e4-1)*variance
                    [R,flag] = chol(G*G'+variance*I);
                    use_qr = flag~=0;
                end
                if use_qr
                    [~,R] = qr([G';tau*I],0);
                end
                white = R'\Z(:,m);
                value = value + wt(m)*(2*sum(log(abs(diag(R))))+real(white'*white));
                if want
                    u = R\white;
                    F = wt(m)*((R\(R'\G))-u*(u'*G));
                    eta(:,m) = real(sum(conj(G).*F,1)).';
                    grad_H = grad_H + 2*F.*amp;
                    Ri = R\I;
                    noise = noise + 2*variance*wt(m)*(sum(abs(Ri(:)).^2)-real(u'*u));
                end
            end
        end
        if want
            d = sum(eta.*gd,2);
            t = sum(eta.*gt,2);
            grad(1:K) = grad(1:K) + d(left)+d(left+1);
            grad(K+1:2*K) = grad(K+1:2*K) + t(left)+t(left+1);
            grad(2*K+1) = grad(2*K+1)+noise;
        end
    end
    if want
        grad_B = zeros(size(B));
        grad_B(:,left) = real(grad_H(:,left)+grad_H(:,left+1));
        grad_B(:,left+1) = imag(grad_H(:,left+1)-grad_H(:,left));
        grad_C = ctx.map'*grad_B;
        grad(2*K+2:end) = grad_C(ctx.free);
        grad = reshape(grad,size(x));
    end
    if ~isfinite(value) || (want && any(~isfinite(grad(:))))
        error('osc_decomp:Nonfinite','The Whittle likelihood or its gradient is not finite at a trial point.');
    end
end
