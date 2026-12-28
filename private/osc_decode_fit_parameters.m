function [a,theta,B,tau,decay,C] = osc_decode_fit_parameters(x,ctx)
% Convert the optimizer vector to damping factors, frequencies, loadings and noise scale.
% Input:
%    x:             Optimizer vector
%    ctx:           Fitting context (K, J, map, free) from osc_initialize_from_spectrum
% Output:
%    a:             Damping factors (K x 1)
%    theta:         Frequencies in radians per sample (K x 1)
%    B:             Loadings (J x 2K)
%    tau:           Observation noise standard deviation
%    decay:         Decay rates, a = exp(-decay) (K x 1)
%    C:             Preconditioned loadings, B = ctx.map*C (J x 2K)
%
% Internal model (the data are divided by their RMS before fitting):
%   x_{k,t} = a_k*R(theta_k)*x_{k,t-1} + e_{k,t},   Cov(e_{k,t}) = (1-a_k^2)*I
%   y_t     = sum_k B(:,2k-1:2k)*x_{k,t} + tau*w_t,  Cov(w_t) = I
% R(theta) is the 2-by-2 rotation by theta radians per sample. Each state has
% stationary covariance I, so the loadings B carry the oscillator amplitudes.
%
% Optimizer vector:
%   x = [log(decay); theta; log(tau); C(ctx.free)]
% In each loading pair one coordinate of one channel is fixed at zero
% (ctx.free is false there). This removes the rotation ambiguity of the pair.
    K = ctx.K;
    J = ctx.J;
    decay = exp(x(1:K));
    a = exp(-decay);
    theta = x(K+1:2*K);
    tau = exp(x(2*K+1));
    C = zeros(J,2*K);
    C(ctx.free) = x(2*K+2:end);
    B = ctx.map*C;
end
