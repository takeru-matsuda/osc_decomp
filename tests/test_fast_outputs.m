function test_fast_outputs(solver)
% Verify that skipping work for unused outputs does not change the fit.
    if nargin<1, solver='fmincon'; end
    prev = rng;
    cleanup = onCleanup(@() rng(prev)); %#ok<NASGU>
    rng(204);
    t = (0:79)/40;
    Y = [sin(2*pi*6*t);cos(2*pi*6*t)] + 0.5*randn(2,80);
    for j=1:2
        args = {Y(1:j,:),40,2,'whittle',[2 18],2,'Solver',solver};
        [p,a,m,v,h] = osc_decomp(args{:});
        [p2,a2] = osc_decomp(args{:});
        assert(isequal(p,p2) && isequal(a,a2));
        [p3,a3,m3] = osc_decomp(args{:});
        assert(isequal(p,p3) && isequal(a,a3) && isequal(m,m3));
        [p4,a4,m4,v4] = osc_decomp(args{:});
        assert(isequal(p,p4) && isequal(a,a4) && isequal(m,m4) && isequal(v,v4));
        assert(all(isfinite(h(:))));
        [fixed,one] = osc_decomp(args{:},'FixedOrder',true,'Grow',true);
        assert(isequal(fixed,p(2,:)) && isequal(one,a(2)));
        [~,extra] = osc_decomp(args{:},'Grow',true);
        assert(all(extra<=a+1e-8));
    end
    args = {Y(1,1:48),40,1,'kalman','Solver',solver};
    [p,a,mu] = osc_decomp(args{:});
    [p2,a2] = osc_decomp(args{:},'Grow',true);
    assert(isequal(p,p2) && isequal(a,a2) && all(isfinite(mu(:))));
    disp('PASS output prefixes, fixed orders, screened Whittle and Kalman fits.');
end
