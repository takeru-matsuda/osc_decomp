# OSC-DECOMP reference

[Getting started](../README.md)

## Fitting a model

`osc_decomp(Y,fs,K_max)` uses multitaper spectral initialization over the full frequency range. The univariate initializer uses the power spectrum. For multivariate series, peaks in the sum of the individual power spectra seed the frequencies, and the leading eigenvector of the cross-spectral matrix at each seed supplies its initial spatial loadings. To choose the likelihood explicitly, pass `'whittle'` or `'kalman'` as the fourth argument. When the objective is omitted, univariate series with fewer than 500 samples and multivariate series with fewer than 200 samples use the Kalman likelihood. Longer series use Whittle.

### Choosing the fitting solver

`'Solver','fmincon'` is the default for Whittle and Kalman fits. For exploratory fits, append `'Solver','fminunc'` to use the quasi-Newton solver. Both solvers use the same spectral initialization, three sets of initial values and analytic likelihood gradients. The `fminunc` path enforces the finite parameter bounds through a logistic transformation. It can run faster and can reach a different local optimum. One solver choice applies to every K in the call.

```matlab
[param,AIC] = osc_decomp(Y,fs,5,'whittle',[1 40],'Solver','fminunc');
```

Place named options after the positional arguments. For example, `osc_decomp(Y,fs,'Solver','fminunc')` uses the default maximum K of 5 and automatic likelihood selection. The named options `'Solver'`, `'FixedOrder'` and `'Grow'` can appear in any order.

With `'Grow',true`, multivariate Whittle fits over consecutive orders also check the preceding model for excess power over three consecutive fitted interior bins. One extra oscillator is proposed near the largest excess within the strongest such window. The screen uses the Whittle log likelihood. If its initial gain exceeds `2*J+1`, one extra start is optimized jointly over all parameters. It replaces the ordinary fit at the same order only if the Whittle likelihood improves. Scoring for order selection follows this comparison. This option defaults to false. It has no effect on univariate, fixed-order or Kalman fits. Local optima remain possible and numerical differences between computers can affect order selection.

### Selecting the number of oscillators

For each order `K`, the second output returns `-2*logL + 2*p`, where `p = (2*J+1)*K + 1` for `J` observed variables. Compare orders on the same data using the same fitting and scoring settings.

| Fit | Log likelihood used for order selection |
| --- | --- |
| Kalman | Stationary Gaussian likelihood at the Kalman fit |
| Whittle, full band and stride 1 | Stationary Gaussian likelihood at the Whittle fit, evaluated once by the Kalman filter |
| Whittle, restricted band or stride greater than 1 | Whittle likelihood on the fitted Fourier bins |

For full-band Whittle fits, the Gaussian likelihood evaluation is exact at the supplied estimates. The resulting AIC is approximate because the parameters maximize a different objective. The filter computes no gradients and does not refit the parameters. A restricted band or stride greater than 1 retains the original Whittle score to avoid introducing frequencies outside the fit. This score gives half weight to DC and the even-length Nyquist bin when present and omits model-independent constants. Its absolute values are on a different scale from the Gaussian scores.

Requesting only the parameters skips order scoring. Requesting `[param,AIC]` skips state smoothing. With three outputs, the smoother runs for every fitted order and its forward pass supplies the Gaussian likelihood where needed. The parameter estimates and AIC are independent of the number of outputs requested.

### Choosing a frequency range (Hz)

With `'whittle'` as the fourth argument, the optional fifth argument is an inclusive frequency range in the same units as `fs` and the optional sixth is the Fourier-bin stride.
The following example fits the first trial of an EEG recording stored in `eeg_raw` (25 channels × samples × trials at 500 Hz).

```matlab
Y = eeg_raw(:,:,1);
Y = Y - mean(Y,2);
[param,AIC,state] = osc_decomp(Y,500,5,'whittle',[1 40]);
[~,K] = min(AIC);
f = param(K).f;
```

- By default the third argument is the maximum oscillator count and all models from 1 to that count are fitted. Append `'FixedOrder',true` to fit only the specified K, as in `osc_decomp(Y,fs,10,'whittle',[1 40],'FixedOrder',true)`. The outputs are scalar structures `param` and `state` and a scalar `AIC`. Access the fields directly, for example `param.f` and `state.mean`.
- An omitted frequency range, `[]`, or `[0 fs/2]` selects the full spectrum. A narrower range requires Whittle. Its limits must satisfy `0 <= low < high <= fs/2` and contain a Fourier bin.
- A restricted interval selects the observed Fourier coefficients entering the likelihood. Oscillator centers may move outside that interval. The stride defaults to 1, which uses every in-band bin for optimization. A stride greater than 1 requires Whittle. For example, `[1 40],2` uses every second bin starting at the first one in the band. For a full-band fit with a stride of 2, pass `[],2`.
- The smoothed means, covariances and phases condition on the full input time series at the fitted parameters. No resampling or band-pass filtering is applied. The observation model assumes zero-mean data. Demean each channel when this is appropriate for the recording.
- The estimator uses reversible spatial scaling, explicit positive noise and damping bounds, and a square-root Kalman filter. Whittle calculations use blocks of frequencies, scalar expressions for one variable, a Hermitian two-by-two elimination for two variables, and Cholesky factors for larger systems. The multivariate calculation uses stacked QR when conditioning is suspect or Cholesky fails. It supports both full-range objectives and restricted Whittle fits with white observation noise. Both likelihoods supply analytic gradients to the optimizer. Kalman fits evaluate the exact likelihood with a square-root filter. For univariate Kalman fits with up to 250 samples, the gradient uses the equivalent stationary covariance matrix when it is well conditioned. All other Kalman gradients differentiate the filter recursions. With `fmincon`, frequency-scaled SQP refines the best start if a Whittle fit stops short of the optimality criterion or a Kalman fit reaches its iteration or evaluation limit. When SQP makes little progress on a Whittle fit with a peak narrower than the Fourier-bin spacing, the code tries a coordinate refinement using analytic derivatives. It also tries this refinement after an iteration-limit or step-size stop. It accepts the refined point only if the likelihood is at least as good to numerical precision and the box-projected gradient meets the optimality tolerance. With `fminunc`, the best start is retried using the same solver if it stops short of its optimality criterion in transformed coordinates. MATLAB reports the solver and exit flag when the best fit still falls short of that criterion. In-band initial frequencies require at least one Fourier bin per requested oscillator. A fit requires at least `max(32,size(Y,1))` observations.
- The first variable defines the phase reference. If an oscillator has zero loading on this variable and nonzero loading elsewhere, the estimator reports an error. Reorder the variables to choose a different reference.

## Extracting fitted components

The [README example](../README.md#fit-your-own-data) selects `K` by minimizing `AIC`. The parameters in `param(K)` and the states in `state(K)` have the same oscillator order. Oscillator `k` occupies state rows `2*k-1` and `2*k`. The first observed variable defines the phase reference. The odd state row gives the waveform for that variable. The damping factor is the fraction of the oscillator amplitude retained after one sample in the absence of innovations.

The field names follow the state-space model. For oscillator `k`, `a(k)` scales the state at each step, `2*pi*f(k)/fs` is the rotation angle in radians per step, and `sigma2(k)` is the innovation variance of each of its two coordinates. The observation noise covariance is `tau2*eye(J)`.

The first variable has the fixed loading pair `[1 0]` for every oscillator. The matrix `c = param(K).c` has size `2*(J-1) × K`. Column `c(:,k)` contains the loading pairs for oscillator `k`. Rows 1 and 2 correspond to variable 2, rows 3 and 4 to variable 3, and so on. For variable `j` from 2 through `J`, the pair is `c(2*j-3:2*j-2,k)`. For a univariate series, `c` has zero rows.

Use the observation matrix to obtain the waveforms for all variables.

```matlab
J = size(Y,1);
c = param(K).c;
H = oscutil.osc_observation_matrix(c,J,K);
states = state(K).mean;

k = 1;                              % Choose any oscillator from 1 to K
pair = [2*k-1, 2*k];
waveform_by_variable = H(:,pair)*states(pair,:);  % Variables by time points
fitted_signal = H*states;                         % Sum of all waveforms for each variable
```

To recover the amplitude and phase of oscillator `k` in each variable, combine its two state coordinates with that variable’s loadings. The real part of `z_by_variable` equals `waveform_by_variable`.

```matlab
z = complex(states(pair(1),:),states(pair(2),:));
gain = complex(H(:,pair(1)),-H(:,pair(2)));
z_by_variable = gain*z;
amplitude_by_variable = abs(z_by_variable);
phase_by_variable = angle(z_by_variable);             % Radians in [-pi, pi]
phase_by_variable(amplitude_by_variable==0) = NaN;    % Phase is undefined at zero amplitude
```

At sample `t`, `state(K).cov(pair,pair,t)` is the 2 × 2 smoothed state covariance for oscillator `k`. For example, `sqrt(state(K).cov(pair(1),pair(1),t))` is the pointwise standard deviation of its waveform for the first variable. The parameter confidence intervals reported by the demos are described under [Confidence intervals](#confidence-intervals).

With `'FixedOrder',true`, the single fitted model is returned directly. For example, to fit three oscillators and extract their center frequencies and waveforms for the first variable, use

```matlab
K = 3;
[param,AIC,state] = osc_decomp(Y,fs,K,'FixedOrder',true);
f = param.f;
waveform = state.mean(1:2:end,:);
```

Here `AIC` is a scalar and the order is `K`. The index returned by `min(AIC)` would always be 1.

For plots of a fixed-order fit, use `osc_plot(state,fs)` and `osc_phase_plot(state,fs)`. After comparing multiple orders, pass `state(K)` instead. Both functions take an optional third argument for the pointwise coverage probability (default approximately 0.683). For phase intervals, the optional fourth argument sets the number of Monte Carlo draws (default 1,000).

## Plotting the fitted spectrum

`osc_spectrum_plot` opens one figure per variable. The gray line is the observed periodogram and the blue line is the sum of the oscillator spectra and white observation noise. The vertical axis shows power density per radian/sample on a logarithmic scale. A dot marks the positive-frequency oscillator with the largest component density at its own center within the displayed range for that variable.

The default view covers zero through the Nyquist frequency. Use `FrequencyRange` to zoom the display and `ShowComponents` to overlay the individual oscillators and noise. These options affect the figure only. For example, after selecting `K` by AIC in the [README example](../README.md#fit-your-own-data), plot the spectrum for each variable with

```matlab
p = param(K);
osc_spectrum_plot(Y,fs,p.a,p.f,p.sigma2,p.tau2,p.c,'ShowComponents',true);
```

For a fixed-order fit, use `p = param`. To label the dominant oscillator by period for annual data, pass `'PeakLabel',@(v) sprintf('%.2f years',1/v)`.

## Confidence intervals

Pass a single structure to `oscutil.kalman_ll_hess`, `oscutil.whittle_ll_hess`, or `oscutil.osc_smooth`. Use `param(K)` after model selection and `param` for a fixed-order fit. The low-level smoother `[state_mean,state_cov] = oscutil.osc_smooth(Y,fs,param(K))` still returns two numeric arrays for one model. Both Hessians and gradients use the coordinate order `[a f sigma2 c(:).' tau2]`. The loading coefficients are stacked one oscillator at a time, and frequencies have the same units as `fs`.

Oz, lynx and sunspot report approximate 95% Wald confidence intervals at the AIC-selected fit. The observed Hessian follows the likelihood used for estimation. Oz uses the 1–40 Hz Whittle likelihood and lynx uses the exact Gaussian likelihood. The sunspot demo fits by full-band Whittle, selects the order with the Gaussian likelihood and computes intervals from the Whittle Hessian. Whittle curvature is computed by differentiating the analytic score on the fitted Fourier bins with the same weights and stride. The Kalman Hessian uses analytic second derivatives. Both use the summed negative log likelihood.

The parameter covariance comes from inverting the observed Hessian after diagonal scaling for numerical conditioning. When the fitted observation noise variance is effectively zero and the likelihood improves toward zero, the demo reports intervals conditional on holding this nuisance variance at its fitted value. The boundary check requires a positive noise score and a distance to zero of at most `eps^(1/3)` in local curvature units. A singular or indefinite information matrix for the free parameters gives an explicit unavailable result. The intervals are local approximations conditional on the selected order. Weak components and fits near a parameter boundary can give inaccurate coverage.

Frequency intervals use the estimated frequency plus or minus 1.96 standard errors, intersected with zero to Nyquist. Period bounds are their reciprocals in reverse order, with an infinite upper bound when the frequency interval reaches zero. For sunspots, the phase difference is the angle of the southern loading pair relative to the north, and the lag in years is the phase in radians divided by `2*pi*frequency`. The delta method propagates the joint covariance of both loadings and the frequency. Angle bounds are shown on a continuous branch around the estimate. An interval spanning a full cycle is displayed as 0 to 360 degrees. The lag interval is unavailable if the phase interval spans a cycle or the frequency interval reaches zero. The bands in the waveform and phase plots describe uncertainty in the smoothed states at each time point.

## Examples

| Script | Example |
| --- | --- |
| [demo_lynx.m](../examples/demo_lynx.m) | Univariate Canadian lynx population series. |
| [demo_eeg_Oz.m](../examples/demo_eeg_Oz.m) | Fit K = 1 through 10 to 10 s of eyes-closed EEG at Oz over 1–40 Hz. Select the minimum in-band AIC and report the selected frequencies, confidence intervals and run times. |
| [demo_eeg_20ch.m](../examples/demo_eeg_20ch.m) | Compare K = 1 through 10 for the joint fit to 20 electrodes from the same 10 s interval over 1–40 Hz. Report the lowest-AIC order in that range, flag a minimum at the upper limit, and plot component RMS and channel spectra for the selected model. |
| [demo_sunspot.m](../examples/demo_sunspot.m) | Multivariate northern and southern sunspot series. |
| [twin_uni.m](../examples/twin_uni.m), [twin_multi.m](../examples/twin_multi.m) | Simulate three oscillators. Display AIC by model order, the selected K, and the simulated and estimated frequencies in Hz. |

Replace `demo_sunspot.m` with the filename of the example you want to run.

```matlab
package_root = fileparts(which('osc_decomp'));
run(fullfile(package_root,'examples','demo_sunspot.m'));
```

The two EEG demos share `EEGExampleData_20ch_10s.mat`, a 20 × 1,600 matrix containing the first 10 seconds of PhysioNet S001R02 at 160 Hz. Its rows are Fp1, Fp2, F7, F3, Fz, F4, F8, T7, C3, Cz, C4, T8, P7, P3, Pz, P4, P8, O1, Oz and O2. This selection adds Oz to the conventional 19 scalp sites. The 1–40 Hz band contains 391 Fourier bins spaced 0.1 Hz apart. On MATLAB R2024b, the 10-second Oz demo selected K = 5. In the joint 20-channel demo, AIC fell at every order through K = 10, including a drop of 958.37 from K = 9 to K = 10. The selected order is the upper end of the tested range. The 20-channel fit uses the complex cross-spectra and estimates a separate loading pair per oscillator and electrode, with Fp1 as the phase reference. The heatmap reports component RMS integrated over 1-40 Hz in microvolts, and the spectral figure shows the 20 observed and fitted marginal spectra.

## Example data sources and reuse

- **EEG.** The 10-second extract from PhysioNet S001R02 is distributed under the Open Data Commons Attribution License v1.0. The accompanying notice describes the channel selection, units and conversion. [EEG attribution and license](../examples/data/EEG_DATA_SOURCE.txt)
- **Sunspots.** `NorthSouthSunspotData.mat` contains monthly northern and southern hemisphere counts from January 1992 through August 2016. Credit WDC-SILSO, Royal Observatory of Belgium, Brussels. SILSO distributes the data under CC BY-NC 4.0, which permits attributed, noncommercial reuse. The two-row MATLAB extract includes the values originally reported for April through August 2016. [SILSO dataset](https://doi.org/10.24414/qnza-ac80) · [Series description](https://www.sidc.be/SILSO/infosnmhem) · [License](https://creativecommons.org/licenses/by-nc/4.0/)
- **Lynx.** `CanadianLynxData.mat` contains 114 annual Canadian lynx trapping counts for 1821–1934. All observations match the series documented by R, which cites Brockwell and Davis (1991), series G, p. 557. [Series documentation](https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/lynx.html)

## Package layout

| Location | What you will find |
| --- | --- |
| Package root | One fitting function, `osc_decomp`, and three plotting functions. [Contents.m](../Contents.m) lists their names. |
| [examples/](../examples/) | Runnable EEG, lynx, sunspot and simulation scripts. |
| [examples/data/](../examples/data/) | Sample recordings and [EEG attribution and license](../examples/data/EEG_DATA_SOURCE.txt). |
| [+oscutil/](../+oscutil/) | Model calculations and low-level helpers, including component spectra, observation matrices, smoothing and likelihood Hessians. |
| [private/](../private/) | Shared spectral initializer, Whittle and Kalman estimation routines, and argument handling. MATLAB locates them automatically. |
| [tests/](../tests/) | Regression tests for estimation, frequency selection, and outputs. |

Call the fitting and plotting functions by their usual names. If your scripts call helpers directly, prefix the function name with `oscutil.`, for example `oscutil.osc_component_spectrum(a,theta,H,freq)` or `oscutil.osc_smooth(Y,fs,param(K))`. Use `which osc_decomp -all` to check the active MATLAB path.

## Tests

After adding the package root to the MATLAB path, run the following tests.

```matlab
package_root = fileparts(which('osc_decomp'));
addpath(fullfile(package_root,'tests'));
test_kalman_gradient
test_whittle_hessian
test_whittle_fast
test_grow_sun
test_fast_outputs
test_aic_rescore
test_frequency_range
test_spectrum_plot
test_twin_stalled_fit
```

Run `test_demo_hessian_intervals('lynx')` to check the getting-started demo, including launch from a fresh package folder and all three figures. Calling `test_demo_hessian_intervals` without an argument refits the Oz, lynx and sunspot examples. `test_demo_eeg_20ch` runs the full 20-channel demo and independently checks the joint in-band AIC for each candidate K.

## References

1. T. Matsuda and F. Komaki. Time series decomposition into oscillation components and phase estimation. *Neural Computation*, Vol. 29, pp. 332–367, 2017.
2. T. Matsuda and F. Komaki. Multivariate time series decomposition into oscillation components. *Neural Computation*, Vol. 29, pp. 2055–2075, 2017.
3. T. Matsuda, F. Homae, H. Watanabe, G. Taga and F. Komaki. Oscillator decomposition of infant fNIRS data. *PLOS Computational Biology*, 2022.
