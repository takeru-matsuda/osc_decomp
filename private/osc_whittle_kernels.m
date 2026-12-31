function [v,gd,gt] = osc_whittle_kernels(omega,decay,theta)
% Positive and negative peaks occupy alternating rows. Columns index bins.
% gd and gt differentiate log(v) in log-decay and frequency coordinates.
    signs = repmat([1;-1],numel(theta),1);
    index = ceil((1:2*numel(theta))'/2);
    d = reshape(decay(index),[],1);
    a = exp(-d);
    delta = omega(:).' - signs.*reshape(theta(index),[],1);
    q = -expm1(-2*d);
    om = -expm1(-d);
    s = 4*a.*sin(delta/2).^2;
    den = om.^2+s;
    v = (0.5*q)./den;
    if nargout>1
        gd = d.*(2*a.^2./q-(2*a.*om-s)./den);
        gt = signs.*2.*a.*sin(delta)./den;
    end
end
