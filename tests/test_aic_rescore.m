function test_aic_rescore(solver)
% Full-band Whittle estimates use the Gaussian score without refitting.
    if nargin<1, solver='fmincon'; end
    state = rng;
    cleanup = onCleanup(@() rng(state)); %#ok<NASGU>
    rng(493);
    fs = 40;
    t = (0:79)/fs;
    data = 3*[sin(2*pi*6*t);cos(2*pi*6*t);sin(2*pi*3*t)]+randn(3,80);
    for j=1:3
        Y = data(1:j,1:80-mod(j,2));
        opt = {'Solver',solver,'Grow',j==2};
        [p,a] = osc_decomp(Y,fs,2,'whittle',opt{:});
        check_gaussian_aic(Y,fs,p,a);
        [ps,as,mu] = osc_decomp(Y,fs,2,'whittle',[0 fs/2],1,opt{:});
        assert(isequal(p,ps) && isequal(a,as) && all(isfinite(mu(:))));
        assert(isequal(p,osc_decomp(Y,fs,2,'whittle',opt{:})));
    end
    % At odd T this narrower interval still contains all the Fourier bins.
    % The same parameters must be returned, but the score must be Whittle.
    band = [0 fs/2-0.1];
    [pb,ab] = osc_decomp(Y,fs,2,'whittle',band,'FixedOrder',true,opt{:});
    assert(isequal(pb,p(2,:)));
    [~,~,nll] = oscutil.whittle_ll_hess(Y,fs,pb,band,1);
    assert(abs(ab-2*(nll+numel(pb)))<1e-7*max(1,abs(ab)));
    [pt,at] = osc_decomp(Y(1,:),fs,1,'whittle',[],2,'Solver',solver);
    [~,~,nll] = oscutil.whittle_ll_hess(Y(1,:),fs,pt,[],2);
    assert(abs(at-2*(nll+numel(pt)))<1e-7*max(1,abs(at)));
    disp('PASS full-band Gaussian AIC, output counts, restricted bands and strides.');
end
