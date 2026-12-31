% OSC-DECOMP - Oscillator decomposition of univariate and multivariate time series.
%
% Fit and plot
%   osc_decomp             - Fit oscillator models to a univariate or multivariate time series.
%   osc_plot               - Plot the smoothed oscillators and their intervals.
%   osc_phase_plot         - Plot oscillator phases and their intervals.
%   osc_spectrum_plot      - Plot the periodogram and fitted spectral components.
%
% Model calculations in the oscutil namespace
%   oscutil.osc_component_spectrum - Evaluate a single component's spectral density.
%   oscutil.osc_observation_matrix - Construct the observation matrix from the loadings.
%   oscutil.osc_unpack_param       - Read a, f, sigma2, c and tau2 from one fitted model.
%   oscutil.osc_smooth             - Smooth the latent states for given parameters.
%   oscutil.whittle_ll_hess        - Evaluate likelihood derivatives for a Whittle fit.
%   oscutil.kalman_ll_hess         - Evaluate likelihood derivatives for a Kalman fit.
%   oscutil.osc_hessian_covariance - Estimate parameter covariance from the Hessian.
%   oscutil.osc_fit_bounds         - Parameter bounds and numerical floors used when fitting.
%
% Getting started from the folder containing osc_decomp.m
%   run(fullfile('examples','demo_lynx.m'))
%   See README.md for installation, model options, examples and tests.
