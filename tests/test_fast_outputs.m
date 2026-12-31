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
        [param,AIC,state] = osc_decomp(args{:});
        check_param(param,j,1:2);
        [param_2,AIC_2] = osc_decomp(args{:});
        assert(isequal(param,param_2) && isequal(AIC,AIC_2));
        assert(isequal(param,osc_decomp(args{:})));
        check_state(state,size(Y,2),1:2);
        [fixed_param,fixed_AIC,fixed_state] = osc_decomp(args{:},'FixedOrder',true,'Grow',true);
        check_state(fixed_state,size(Y,2),2);
        assert(isequal(fixed_state,state(2)));
        check_param(fixed_param,j,2);
        assert(isequal(fixed_param,param(2)) && isequal(fixed_AIC,AIC(2)));
        [~,grow_AIC] = osc_decomp(args{:},'Grow',true);
        assert(all(grow_AIC<=AIC+1e-8));
    end
    args = {Y(1,1:48),40,1,'kalman','Solver',solver};
    [param,AIC,state] = osc_decomp(args{:});
    [param_2,AIC_2] = osc_decomp(args{:},'Grow',true);
    assert(isequal(param,param_2) && isequal(AIC,AIC_2));
    check_state(state,48,1);
    disp('PASS output prefixes, fixed orders, screened Whittle and Kalman fits.');
end
