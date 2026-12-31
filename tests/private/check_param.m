function check_param(param,J,orders)
% Verify one unpadded struct per fitted order, in the same order as AIC.
    assert(isstruct(param) && isequal(size(param),[1 numel(orders)]));
    assert(isequal(sort(fieldnames(param)),sort({'a';'f';'sigma2';'c';'tau2'})));
    for m=1:numel(orders)
        K = orders(m);
        p = param(m);
        assert(isequal(size(p.a),[1 K]) && isequal(size(p.f),[1 K]));
        assert(isequal(size(p.sigma2),[1 K]) && isscalar(p.tau2));
        assert(isequal(size(p.c),[2*(J-1) K]));
        assert(all(isfinite([p.a p.f p.sigma2 p.c(:).' p.tau2])) && issorted(p.f));
    end
end
