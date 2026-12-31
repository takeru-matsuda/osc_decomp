# Oscillator Decomposition (OSC-DECOMP)

OSC-DECOMP extracts oscillators from a univariate or multivariate time series in a data-driven manner. It estimates the number, frequencies, and powers of the oscillators without requiring the user to choose band-pass filters in advance. The method uses a linear Gaussian state-space model and Kalman smoothing to estimate each oscillator’s amplitude and phase over time.

![A simulated time series and three estimated components with center frequencies of 19.8, 50.6, and 75.2 Hz.](docs/decomposition.svg)

*The figure shows the first 0.5 s of a 4 s simulation. The components and their center frequencies were estimated from the full series.* [Reproduce the figure](docs/make_readme_figure.m)

## Quick start

OSC-DECOMP requires MATLAB R2020b or later and Optimization Toolbox. No compilation is needed.

Extract the archive and set the MATLAB current folder to the directory containing `osc_decomp.m`. Run the Canadian lynx example to check the installation.

```matlab
addpath(pwd)  % Add only the folder containing osc_decomp.m
run(fullfile('examples','demo_lynx.m'))
```

The script fits models with one to six oscillators to the log-transformed Canadian lynx data. It selects the model with the lowest Akaike information criterion (AIC), reports the estimated periods in years with approximate 95% confidence intervals, and plots the waveforms, phases, and fitted spectrum.

After the script finishes, `K` is the selected number of oscillators. In the MATLAB workspace, `param(K).f` gives their center frequencies and `state(K).phase` gives their phases over time.

Users of v2.1.0 or earlier should see the [migration guide](docs/migration.md).

## Fit your own data

Use equally spaced observations. Supply a univariate series as a row vector. For a multivariate series, put each variable in a row of `Y` and each time point in a column.

The example below uses monthly sunspot numbers for the Northern and Southern Hemispheres. Skip these two lines if you already have data in `Y`.

```matlab
data = load(fullfile('examples','data','NorthSouthSunspotData.mat'));
Y = log(1 + data.dat);
```

Set `fs` to the number of observations per unit of time and `K_max` to the largest number of oscillators to consider. The model assumes a zero mean for each variable, so we center each row before fitting.

```matlab
fs = 12;
K_max = 5;
Y = Y - mean(Y,2);

[param,AIC,state] = osc_decomp(Y,fs,K_max);
[~,K] = min(AIC);         % Number of oscillators in the model with the lowest AIC

f = param(K).f;           % Center frequencies of the selected oscillators
phase = state(K).phase;   % One row per oscillator
```

By default, each output is a `1 × K_max` array. The element at index `K` corresponds to the model with `K` oscillators.

| Output | Type | Description |
| --- | --- | --- |
| `param` | Structure array | Estimated model parameters |
| `AIC` | Numeric vector | Akaike information criterion values |
| `state` | Structure array | Smoothed state means, covariances, and phases |

The field sizes below depend on the number of oscillators `K`, the number of observed variables `J`, and the number of time points `T`. The sunspot data have `J = 2` and `T = 296`.

### Inspect the fitted parameters

The oscillators are ordered by increasing center frequency. The damping factors follow the same order. Each period is the reciprocal of the corresponding center frequency.

```matlab
a = param(K).a;
c = param(K).c;
period = 1 ./ f;
```

For the monthly sunspot data, `fs = 12` means 12 observations per year. Frequencies are in cycles per year and periods are in years.

| Field | Size | Meaning |
| --- | --- | --- |
| `param(K).a` | `1 × K` | Damping factors |
| `param(K).f` | `1 × K` | Center frequencies in cycles per unit of time |
| `param(K).sigma2` | `1 × K` | Innovation variances |
| `param(K).c` | `2*(J-1) × K` | Loading pairs for variables 2 through `J`, one column per oscillator |
| `param(K).tau2` | Scalar | Observation noise variance shared by all variables |

For the sunspot data, `c` is a `2 × K` matrix. Column `c(:,k)` contains the two coefficients that relate oscillator `k` to the Southern Hemisphere series. For a univariate series, `c` is an empty `0 × K` matrix.

### Extract the components

Each oscillator has two state variables. The odd-numbered rows of `state(K).mean` give the waveforms for the first observed variable. At each time point, the amplitude is the Euclidean norm of the two coordinates.

```matlab
waveform = state(K).mean(1:2:end,:);
amplitude = hypot(waveform,state(K).mean(2:2:end,:));
```

Row `k` of `waveform`, `amplitude`, and `phase` describes the oscillator with center frequency `f(k)`. For the sunspot data, `waveform(1,:)` is the lowest-frequency component of the Northern Hemisphere series.

| Field | Size | Meaning |
| --- | --- | --- |
| `state(K).mean` | `2K × T` | Smoothed state means, two consecutive rows per oscillator |
| `state(K).cov` | `2K × 2K × T` | Smoothed state covariance matrix at each time point |
| `state(K).phase` | `K × T` | Phases in radians relative to the first observed variable |

To plot the waveforms and phases with pointwise intervals, pass the selected model’s state estimates to both plotting functions.

```matlab
osc_plot(state(K),fs)
osc_phase_plot(state(K),fs)
```

The [reference guide](docs/reference.md#extracting-fitted-components) explains how to recover components for the other observed variables and use `state(K).cov` to quantify uncertainty.

### Model selection

If you only need parameter estimates and AIC values, omit the third output to skip Kalman smoothing.

```matlab
[param,AIC] = osc_decomp(Y,fs,K_max);
[~,K] = min(AIC);
```

By default, `osc_decomp` estimates the parameters using the exact Gaussian likelihood for shorter series and the Whittle likelihood for longer series. The [cutoff](docs/reference.md#fitting-a-model) depends on the number of variables.

In both cases, `osc_decomp` [computes AIC](docs/reference.md#selecting-the-number-of-oscillators) from the Gaussian log likelihood evaluated by the Kalman filter. After a Whittle fit, the filter uses the Whittle estimates without refitting the model, so AIC is approximate.

### Optional settings

**Fixed number of oscillators.** If you already know how many oscillators to fit, set `'FixedOrder'` to `true`. For example, the following call fits only the model with three oscillators.

```matlab
[param,AIC,state] = osc_decomp(Y,fs,3,'FixedOrder',true);
f = param.f;
phase = state.phase;
```

Here `param` and `state` are scalar structures and `AIC` is a single value. Use `osc_plot(state,fs)` and `osc_phase_plot(state,fs)` to plot this fit.

**Frequency range.** The EEG examples use `'whittle',[1 40]` to fit models over 1–40 Hz. Estimated center frequencies can lie outside this band. Smoothing uses the entire time series. If you restrict the frequency range, `osc_decomp` computes AIC from the Whittle likelihood over the specified range.

**Initial values.** For multivariate Whittle fits, `'Grow',true` lets `osc_decomp` evaluate an additional set of initial values derived from the fitted model with one fewer oscillator. It runs an extra optimization only if the initial improvement in the Whittle log likelihood is large enough. This option is off by default and may increase computation time. See [solver and initialization options](docs/reference.md#choosing-the-fitting-solver).

## Examples

| Data | MATLAB examples |
| --- | --- |
| Canadian lynx data | [Estimate cycle lengths](examples/demo_lynx.m) |
| Monthly sunspot numbers | [Estimate the phase difference and time lag between hemispheres](examples/demo_sunspot.m) |
| Resting-state EEG (eyes closed) | [Analyze the Oz channel](examples/demo_eeg_Oz.m) or [fit a joint model to 20 channels](examples/demo_eeg_20ch.m) |
| Simulated time series | Compare true and estimated frequencies for [univariate](examples/twin_uni.m) and [bivariate](examples/twin_multi.m) series |

See the [reference guide](docs/reference.md) for fitting options, plots, confidence intervals, and tests.

The example data are subject to [separate terms of use](NOTICE).

## References

Please cite the first paper for univariate analyses and the second for multivariate analyses. The third paper applies oscillator decomposition to infant fNIRS data.

1. Matsuda, T., and Komaki, F. (2017). [Time series decomposition into oscillation components and phase estimation](https://doi.org/10.1162/NECO_a_00916). *Neural Computation*, 29(2), 332–367.
2. Matsuda, T., and Komaki, F. (2017). [Multivariate time series decomposition into oscillation components](https://doi.org/10.1162/neco_a_00981). *Neural Computation*, 29(8), 2055–2075.
3. Matsuda, T., Homae, F., Watanabe, H., Taga, G., and Komaki, F. (2022). [Oscillator decomposition of infant fNIRS data](https://doi.org/10.1371/journal.pcbi.1009985). *PLOS Computational Biology*, 18(3), e1009985.

## Contact

For questions, comments, or bug reports, please contact [Takeru Matsuda](mailto:matsuda@mist.i.u-tokyo.ac.jp).
