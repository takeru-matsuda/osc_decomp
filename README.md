# Oscillator Decomposition (OSC-DECOMP)

OSC-DECOMP extracts oscillators from a univariate or multivariate time series in a data-driven manner. It estimates their frequencies, amplitudes and phases and compares models with different numbers of oscillators using AIC.

**Upgrading from v1.0.0?** The [v1.0.0 archive](https://github.com/takeru-matsuda/osc_decomp/tree/7e8e0665eacae9f3db37637e606a07657b3f5d08) preserves the MATLAB code, example data and documentation from May 27, 2022. See the [migration guide](docs/migration.md) for changes to fitting calls, likelihood selection and AIC, including notes on the 2026 revisions.

## Quick start

Requires MATLAB R2020b or later and Optimization Toolbox. All calculations use MATLAB code. No compiler or build step is needed. Open the folder containing `osc_decomp.m` as the MATLAB Current Folder. Add only this folder to the path and run the Canadian lynx demo.

```matlab
addpath(pwd)
run(fullfile('examples','demo_lynx.m'))
```

The demo fits one to six oscillators, reports the periods of the selected model with approximate 95% confidence intervals, and plots the components, phases and spectrum.

## Fit your own data

Use one row per channel and one column per sample. This example fits one to five oscillators to 500 Hz EEG over 1–40 Hz and selects the order `K` by AIC.

```matlab
fs = 500;
Y = Y - mean(Y,2);
[param,aic,mu,V,phase] = osc_decomp(Y,fs,5,'whittle',[1 40]);
[~,K] = min(aic);

% One row per oscillator, one column per sample (channel 1)
states = mu(1:2*K,:,K);
waveform = states(1:2:end,:);
amplitude = hypot(waveform,states(2:2:end,:));
phaseRad = phase(1:K,:,K);

% Parameters of the selected model, in ascending frequency order
damping = param(K,1:K);
frequenciesHz = param(K,K+(1:K));
innovationVariance = param(K,2*K+(1:K));
noiseVariance = param(K,(2*size(Y,1)+1)*K+1);
```

For oscillator `k`, `waveform(k,:)` is its smoothed contribution to channel 1, `amplitude(k,:)` is the magnitude of its two smoothed coordinates, and `phaseRad(k,:)` is its phase in radians. Its center frequency is `frequenciesHz(k)`. For multichannel waveforms, spatial loadings and state uncertainty, see [Extracting fitted components](docs/reference.md#extracting-fitted-components).

The 1–40 Hz range selects Fourier bins for the Whittle likelihood. Fitted center frequencies can fall outside that band. Smoothing uses the full time series.

For the full frequency range with no skipped bins (the default), AIC uses the Gaussian log likelihood from the Kalman filter. After a Whittle fit, the filter evaluates the fitted parameters once, giving an approximate AIC without reoptimizing. With a narrower range such as 1–40 Hz or a stride greater than one, AIC uses the Whittle likelihood on the fitted bins. This change from v2.0.0 can affect the selected order for full-band Whittle fits.

For model selection alone, request only the first two outputs. This skips state smoothing without changing the fitted parameters or AIC. With three or more outputs, states are smoothed for every fitted order. For multichannel Whittle fits over several orders, an optional extra starting point can be screened using the preceding fit. It costs additional time when the screen passes. See the [solver and initialization options](docs/reference.md#choosing-the-fitting-solver).

```matlab
[param,aic] = osc_decomp(Y,fs,5,'whittle',[1 40]);
[paramExtra,aicExtra] = osc_decomp(Y,fs,5,'whittle',[1 40],'Grow',true);
```

## Examples

| Data | MATLAB script |
| --- | --- |
| Annual Canadian lynx counts | [demo_lynx.m](examples/demo_lynx.m) |
| Eyes-closed EEG, 10 s at Oz or across 20 electrodes | [demo_eeg_Oz.m](examples/demo_eeg_Oz.m) · [demo_eeg_20ch.m](examples/demo_eeg_20ch.m) |
| Northern and southern hemisphere sunspots | [demo_sunspot.m](examples/demo_sunspot.m) |
| Simulated oscillators in one or more channels | [twin_uni.m](examples/twin_uni.m) · [twin_multi.m](examples/twin_multi.m) |

See the [reference guide](docs/reference.md) for fitting options, plots, confidence intervals and tests.

## License

The MATLAB code and accompanying documentation are licensed under the MIT License. [License text](LICENSE)

Each dataset in `examples/data/` has its own reuse terms. The PhysioNet EEG extract uses ODC-By 1.0. The sunspot data from WDC-SILSO, Royal Observatory of Belgium, use CC BY-NC 4.0 (noncommercial use). [Software and data notice](NOTICE) · [Data sources](docs/reference.md#example-data-sources-and-reuse)

## References

To cite the software, use the [citation file](CITATION.cff). For the method, cite the univariate [1] or multivariate [2] paper as appropriate.

1. T. Matsuda and F. Komaki. Time series decomposition into oscillation components and phase estimation. *Neural Computation*, Vol. 29, pp. 332–367, 2017.
2. T. Matsuda and F. Komaki. Multivariate time series decomposition into oscillation components. *Neural Computation*, Vol. 29, pp. 2055–2075, 2017.
3. T. Matsuda, F. Homae, H. Watanabe, G. Taga and F. Komaki. Oscillator decomposition of infant fNIRS data. *PLOS Computational Biology*, 2022.

## Contact

For any comments, questions, or bug reports, please contact Takeru Matsuda ([matsuda@mist.i.u-tokyo.ac.jp](mailto:matsuda@mist.i.u-tokyo.ac.jp)).
