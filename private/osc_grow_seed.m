function [trial,trial_ctx] = osc_grow_seed(previous,ctx,lb,ub,stride,normalizer)
% Optional multichannel Whittle start, following oscdecomp 0.3.2.
% Use the same frequency grid and normalized data as the existing fit.
    trial = [];
    trial_ctx = ctx;
    if isempty(previous) || numel(ctx.omega)<3
        return
    end
    H = previous.B(:,1:2:end)-1i*previous.B(:,2:2:end);
    v = osc_whittle_kernels(ctx.omega,previous.decay,previous.theta);
    mass = sum(abs(H).^2,1);
    expected = ctx.J*previous.tau^2 + kron(mass,[1 1])*v;
    ratio = sum(abs(ctx.Z).^2,1)./expected;
    ratio(ctx.omega<=0 | ctx.omega>=pi-4*eps(pi) | ~isfinite(ratio) | ratio<=1) = 0;
    i = 2:numel(ratio)-1;
    i = i(ratio(i-1)>0 & ratio(i)>0 & ratio(i+1)>0);
    if isempty(i), return; end
    [~,j] = max(ratio(i-1)+ratio(i)+ratio(i+1));
    window = i(j)+(-1:1);
    [~,j] = max(ratio(window));
    peak = window(j);
    width = min(0.3,2*pi*double(stride)/ctx.T);
    h = ctx.Z(:,peak)*sqrt(width*(1-1/ratio(peak))/2);
    % Each pair gets its own phase reference, including retained pairs.
    C = ctx.map\[previous.B real(h) -imag(h)];
    trial_ctx.free = true(size(C));
    for k=1:ctx.K
        pair = 2*k-1:2*k;
        [~,anchor] = max(sum(C(:,pair).^2,2));
        row = C(anchor,pair);
        amp = hypot(row(1),row(2));
        if ~(amp>0 && isfinite(amp)), return; end
        C(:,pair) = C(:,pair)*([row(1),-row(2);row(2),row(1)]/amp);
        trial_ctx.free(anchor,pair(2)) = false;
        trial_ctx.anchors(k) = anchor;
    end
    x = [log(previous.decay);log(width);previous.theta;ctx.omega(peak); ...
         log(previous.tau);C(trial_ctx.free)];
    x = max(lb,min(ub,x));
    if any(~isfinite(x)), return; end
    % One oscillator adds 2J+1 parameters. Screen before calling a solver.
    gain = normalizer*(previous.value-osc_whittle_objective(x,trial_ctx));
    if isfinite(gain) && gain>2*ctx.J+1
        trial = x;
    end
end
