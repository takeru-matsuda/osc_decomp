function check_gaussian_aic(Y,fs,param,aic)
% Independently form the joint covariance for small test cases, in data units.
    [J,T] = size(Y);
    lag = (1:T)'-(1:T);
    for k=1:size(param,1)
        count = (2*J+1)*k+1;
        row = param(k,1:count);
        H = oscutil.osc_observation_matrix(row(3*k+1:end-1),J,k);
        S = row(end)*eye(J*T);
        for j=1:k
            G = H(:,2*j-1:2*j);
            angle = (2*pi*row(k+j)/fs)*lag;
            cov = row(2*k+j)/(-expm1(2*log(row(j))))*row(j).^abs(lag);
            S = S+kron(cov.*cos(angle),G*G')+kron(cov.*sin(angle),G*[0 -1;1 0]*G');
        end
        L = chol(S,'lower');
        z = L\Y(:);
        ref = J*T*log(2*pi)+2*sum(log(diag(L)))+z'*z+2*count;
        assert(abs(aic(k)-ref)<1e-7*max(1,abs(ref)),'Gaussian AIC mismatch at K=%d.',k);
    end
end
