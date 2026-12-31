function test_aic_rescore(solver)
% Full-band Whittle estimates use the Gaussian score without refitting.
    if nargin<1, solver='fmincon'; end
    saved_rng = rng;
    cleanup = onCleanup(@() rng(saved_rng)); %#ok<NASGU>
    rng(493);
    fs = 40;
    t = (0:79)/fs;
    data = 3*[sin(2*pi*6*t);cos(2*pi*6*t);sin(2*pi*3*t)]+randn(3,80);
    for j=1:3
        Y = data(1:j,1:80-mod(j,2));
        opt = {'Solver',solver,'Grow',j==2};
        [param,AIC] = osc_decomp(Y,fs,2,'whittle',opt{:});
        check_param(param,j,1:2);
        check_gaussian_aic(Y,fs,param,AIC);
        [full_param,full_AIC,state] = osc_decomp(Y,fs,2,'whittle',[0 fs/2],1,opt{:});
        assert(isequal(param,full_param) && isequal(AIC,full_AIC));
        check_state(state,size(Y,2),1:2);
        assert(isequal(param,osc_decomp(Y,fs,2,'whittle',opt{:})));
    end
    % At odd T this narrower interval still contains all the Fourier bins.
    % The same parameters must be returned, but the score must be Whittle.
    band = [0 fs/2-0.1];
    [band_param,band_AIC] = osc_decomp(Y,fs,2,'whittle',band,'FixedOrder',true,opt{:});
    assert(isequal(band_param,param(2)));
    [~,~,nll] = oscutil.whittle_ll_hess(Y,fs,band_param,band,1);
    assert(abs(band_AIC-2*(nll+(2*size(Y,1)+1)*2+1))<1e-7*max(1,abs(band_AIC)));
    [stride_param,stride_AIC] = osc_decomp(Y(1,:),fs,1,'whittle',[],2,'Solver',solver);
    [~,~,nll] = oscutil.whittle_ll_hess(Y(1,:),fs,stride_param,[],2);
    assert(abs(stride_AIC-2*(nll+4))<1e-7*max(1,abs(stride_AIC)));
    disp('PASS full-band Gaussian AIC, output counts, restricted bands and strides.');
end
