function check_state(state,T,orders)
% Each fitted order has its own arrays with no padding.
    assert(isstruct(state) && isequal(size(state),[1 numel(orders)]));
    assert(isequal(sort(fieldnames(state)),sort({'mean';'cov';'phase'})));
    for m=1:numel(orders)
        K = orders(m);
        s = state(m);
        assert(isequal(size(s.mean),[2*K T]));
        assert(isequal(size(s.cov),[2*K 2*K T]));
        assert(isequal(size(s.phase),[K T]));
        assert(all(isfinite(s.mean(:))) && all(isfinite(s.cov(:))));
        assert(isequal(s.phase,atan2(s.mean(2:2:end,:),s.mean(1:2:end,:))));
    end
end
