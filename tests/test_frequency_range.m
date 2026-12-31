function test_frequency_range
% Run with the package root and this directory on the MATLAB path.
    rng(42);
    fs = 64;
    T = 128;
    t = (0:T-1)/fs;
    Y = [sin(2*pi*8*t)+0.35*randn(1,T); cos(2*pi*8*t+0.3)+0.35*randn(1,T)];
    for channels=1:2
        data = Y(1:channels,:);
        [param,aic,mu,v,phase] = osc_decomp(data,fs,1,'whittle',[3.99 14],2);
        check_fit(data,fs,param,aic,mu,v,phase,[3.99 14],2);
        assert(abs(param(1,2)-8)<1,'Did not recover the in-band oscillator.');
        [ss_interval_first{1:5}] = osc_decomp(data,fs,1,'whittle',2,[3.99 14]);
        assert(isequal(ss_interval_first,{param,aic,mu,v,phase}));
    end
    % The solver is optional and can be combined with either likelihood and fixed K.
    for channels=1:2
        data = Y(1:channels,:);
        [default_fit{1:5}] = osc_decomp(data,fs,1,'whittle',[4 14],2);
        [explicit_fit{1:5}] = osc_decomp(data,fs,1,'whittle',[4 14],2,'Solver','fmincon');
        assert(isequal(default_fit,explicit_fit));
        [param,aic,mu,v,phase] = osc_decomp(data,fs,2,'whittle',[4 14],2,'Solver','fminunc');
        check_fit(data,fs,param,aic,mu,v,phase,[4 14],2);
        [fixed{1:5}] = osc_decomp(data,fs,2,'whittle',[4 14],2,'FixedOrder',true,"Solver","FMINUNC");
        assert(isequal(fixed,{param(2,:),aic(2),mu(:,:,2),v(:,:,:,2),phase(:,:,2)}));
        % These short records choose Kalman when only named arguments are supplied.
        [par,ai] = osc_decomp(data,fs,1,'Solver','fminunc','FixedOrder',true);
        [~,~,nll] = oscutil.kalman_ll_hess(data,fs,par);
        assert(abs(ai-2*(nll+numel(par)))<1e-7*max(1,abs(ai)));
    end
    series = Y(1,1:64);
    [param_default,aic_default] = osc_decomp(series,fs,'Solver','fminunc','FixedOrder',true);
    [param_five,aic_five] = osc_decomp(series,fs,5,'kalman','FixedOrder',true,'Solver','fminunc');
    assert(isequal(param_default,param_five) && isequal(aic_default,aic_five));
    expect_error(@() osc_decomp(Y,fs,1,'Solver','fmin'), 'osc_decomp:Solver');
    expect_error(@() osc_decomp(Y,fs,1,'whittle','Solver'));
    expect_error(@() osc_decomp(Y,fs,1,'Solver',false));
    expect_error(@() osc_decomp(Y,fs,1,'kalman',[4 12],'Solver','fminunc'), 'osc_decomp:FrequencyObjective');
    for channels=1:2
        expect_error(@() osc_decomp(Y(1:channels,:),fs,1,'unknown'), 'osc_decomp:Objective');
    end
    % Check the automatic likelihood on both sides of each channel-count cutoff.
    signal = filter(1,[1 -1.3 0.85],randn(1,500));
    data = [signal;0.6*signal]+0.3*randn(2,500);
    inputs = {data(1,1:499),data(1,:),data(:,1:199),data(:,1:200)};
    objectives = {'kalman','whittle','kalman','whittle'};
    for j=1:numel(inputs)
        data = inputs{j};
        [reference{1:5}] = osc_decomp(data,fs,1,objectives{j});
        [via_main{1:5}] = osc_decomp(data,fs,1);
        assert(all(cellfun(@(v) all(isfinite(v(:))),reference)));
        assert(isequal(via_main,reference));
    end
    % Multiple K and returned cross-covariances, odd length, fractional Hz bounds.
    data = Y(:,1:end-1);
    for channels=1:2
        series = data(1:channels,:);
        [param,aic,mu,v,phase] = osc_decomp(series,fs,2,'whittle',[0 15.25]);
        check_fit(series,fs,param,aic,mu,v,phase,[0 15.25]);
        [one{1:5}] = osc_decomp(series,fs,2,'whittle',[0 15.25],'FixedOrder',true);
        assert(isequal(one,{param(2,:),aic(2),mu(:,:,2),v(:,:,:,2),phase(:,:,2)}));
    end
    % Verify a selected Nyquist bin and an omitted stride.
    [param,aic,mu,v,phase] = osc_decomp(Y(1,:),fs,1,'whittle',[5 32]);
    check_fit(Y(1,:),fs,param,aic,mu,v,phase,[5 32]);
    [with_ss_interval{1:5}] = osc_decomp(Y(1,:),fs,1,'whittle',[5 32],1);
    assert(isequal(with_ss_interval,{param,aic,mu,v,phase}));
    for limits={[-1 9],[8 7],[0 33],[2 NaN],[3.01 3.10]}
        expect_error(@() osc_decomp(Y,fs,1,'whittle',limits{1}));
    end
    for ss_interval={0,-1,1.5,Inf,NaN,[1 2]}
        expect_error(@() osc_decomp(Y,fs,1,'whittle',[4 12],ss_interval{1}));
    end
    expect_error(@() osc_decomp(Y,fs,1,'whittle',1,42));
    expect_error(@() osc_decomp(Y,fs,1,'kalman',[4 12]), 'osc_decomp:FrequencyObjective');
    % Invalid combinations are rejected before any fit runs.
    expect_error(@() osc_decomp(Y,fs,1,'kalman',[],2), 'osc_decomp:StrideObjective');
    expect_error(@() osc_decomp(Y,fs,1,'kalman',2), 'osc_decomp:StrideObjective');
    expect_error(@() osc_decomp(Y(1,:),fs,10,'whittle',[4 6]), 'osc_decomp:TooManyOscillators');
    expect_error(@() osc_decomp(Y(1,:)',fs,1), 'osc_decomp:Orientation');
    % An integer-typed sampling rate gives the same fit, and the caller's warning state is kept.
    previous = warning('query','MATLAB:nearlySingularMatrix');
    restore_warning = onCleanup(@() warning(previous.state,'MATLAB:nearlySingularMatrix'));
    warning('off','MATLAB:nearlySingularMatrix');
    [as_double{1:5}] = osc_decomp(Y(1,:),fs,1,'whittle',[4 12]);
    [as_integer{1:5}] = osc_decomp(Y(1,:),int32(fs),1,'whittle',[4 12]);
    assert(isequal(as_double,as_integer),'An integer-typed fs changed the fit.');
    state = warning('query','MATLAB:nearlySingularMatrix');
    assert(strcmp(state.state,'off'),'osc_decomp changed the caller''s warning state.');
    clear restore_warning
    % Strong channel dependence should still yield a finite fit.
    near_rank_one = [Y(1,:); Y(1,:)+1e-6*Y(2,:)];
    for method={'fmincon','fminunc'}
        [par,ai,mn,cv,ph] = osc_decomp(near_rank_one,fs,1,'whittle',[3 15],'Solver',method{1});
        assert(all(isfinite([par(:);ai(:);mn(:);cv(:);ph(:)])));
    end
    % The explicit full band and the default give identical results.
    [a{1:5}] = osc_decomp(Y(1,:),fs,1,'whittle');
    [b{1:5}] = osc_decomp(Y(1,:),fs,1,'whittle',1,[0 fs/2]);
    assert(isequaln(a,b));
    check_gaussian_aic(Y(1,:),fs,a{1},a{2});
    [ss_interval_only{1:5}] = osc_decomp(Y(1,:),fs,1,'whittle',2);
    [full_band{1:5}] = osc_decomp(Y(1,:),fs,1,'whittle',[],2);
    assert(isequal(ss_interval_only,full_band));
    check_fit(Y(1,:),fs,full_band{:},[0 fs/2],2);
    check_stride_hessian(fs);
    disp('PASS: band Whittle AIC, univariate/multivariate, Whittle stride options, K=1:2, endpoints, phase, smoothing and input checks.');
end

function check_fit(Y,fs,param,aic,mu,covariance,phase,band,ss_interval)
    [J,T] = size(Y);
    MAX_OSC = size(param,1);
    n = 0:floor(T/2);
    use = n(n*fs/T>=band(1) & n*fs/T<=band(2));
    if nargin>=9
        use = use(1:ss_interval:end);
    end
    Z = fft(Y,[],2)/sqrt(T);
    for k=1:MAX_OSC
        row = param(k,1:(2*J+1)*k+1);
        neglog = 0;
        H = oscutil.osc_observation_matrix(row(3*k+1:end-1),J,k);
        for bin=use
            w = 2*pi*bin/T;
            S = row(end)*eye(J);
            for j=1:k
                cols = 2*j-1:2*j;
                theta = row(k+j)*2*pi/fs;
                F = row(j)*[cos(theta) -sin(theta); sin(theta) cos(theta)];
                G = H(:,cols)/(eye(2)-F*exp(-1i*w));
                S = S+row(2*k+j)*(G*G');
            end
            z = Z(:,bin+1);
            weight = 1-0.5*(bin==0 || 2*bin==T);
            neglog = neglog+weight*(log(real(det(S)))+real(z'*(S\z)));
        end
        expected = 2*neglog+2*((2*J+1)*k+1);
        assert(abs(aic(k)-expected)<1e-7*max(1,abs(expected)));
        [mean_ref,cov_ref] = oscutil.osc_smooth(Y,fs,row);
        actual = mu(1:2*k,:,k);
        assert(norm(actual-mean_ref,'fro')<5e-6*(1+norm(mean_ref,'fro')));
        diff = covariance(1:2*k,1:2*k,:,k)-cov_ref;
        assert(norm(diff(:))<5e-6*(1+norm(cov_ref(:))));
        assert(isequal(phase(1:k,:,k),atan2(actual(2:2:end,:),actual(1:2:end,:))));
    end
end

function check_stride_hessian(fs)
% The Hessian and AIC use the same band, stride and endpoint weights.
    rng(19);
    y = filter(1,[1 -1.2 0.7],randn(1,512))+randn(1,512);
    band = [2 fs/2];
    ss_interval = 2;
    [param,aic] = osc_decomp(y,fs,1,'whittle',band,ss_interval);
    [H,~,nll] = oscutil.whittle_ll_hess(y,fs,param,band,ss_interval);
    assert(all(isfinite(H(:))) && abs(2*(nll+numel(param))-aic)<1e-7*max(1,abs(aic)));
end

function expect_error(call,identifier)
    try
        call();
    catch err
        if nargin>1
            assert(strcmp(err.identifier,identifier));
        else
            assert(startsWith(err.identifier,'osc_decomp:') || startsWith(err.identifier,'MATLAB:'));
        end
        return
    end
    error('test_frequency_range:ExpectedError','Expected a validation error.');
end
