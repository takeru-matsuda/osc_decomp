# Upgrading OSC-DECOMP

## Changes since v2.0.0

For a full-band Whittle fit with stride 1, the current code evaluates the stationary Gaussian log likelihood at each Whittle estimate using a Kalman filter. This changes the AIC scale and can change the selected order. There is no second optimization. The Whittle Hessian still describes the fit. Restricted frequency ranges and strides greater than one retain the fitted-bin Whittle score. To reproduce a published v2.0.0 analysis, use the [v2.0.0 archive](https://github.com/takeru-matsuda/osc_decomp/tree/v2.0.0).

## Moving from v1.0.0 to v2.0.0

The [v1.0.0 archive](https://github.com/takeru-matsuda/osc_decomp/tree/7e8e0665eacae9f3db37637e606a07657b3f5d08) preserves the May 27, 2022 snapshot (`7e8e066`), including `detail.pdf`, the original demos and their data. To reproduce an analysis, use the code and data from the revision used for that analysis.

Install v2.0.0 in a clean folder. Remove older copies from the MATLAB path and add only the new package root. Use `which osc_decomp -all` to confirm which copy MATLAB will run.

## Update fitting calls

Calls such as `osc_decomp(Y,fs)` and `osc_decomp(Y,fs,Kmax)` still work for supported inputs. The five outputs keep their order. Use one row per channel, with at least `max(32,size(Y,1))` samples per channel.

In v1.0.0, the fourth argument set the maximum AR or VAR order for initialization. The fifth and sixth arguments selected the optimizer and gradient option. In v2.0.0, initialization uses multitaper spectra. The fourth argument selects the likelihood. The optional fifth and sixth arguments specify the frequency range and Fourier-bin stride for Whittle fitting.

```matlab
% v1.0.0 example
% [p,aic] = osc_decomp(Y,fs,6,20,'quasi-newton',true);

% v2.0.0 with the time-domain likelihood and quasi-Newton solver
[p,aic] = osc_decomp(Y,fs,6,'kalman','Solver','fminunc');
```

The new default solver is `fmincon`. Both solvers use analytic gradients. Changes in initialization, parameterization and optimization can affect the estimates even when both versions use the same likelihood.

## Choose the likelihood and compare orders

- The v1.0.0 demos fit the time-domain model. To keep that likelihood in v2.0.0, request `'kalman'` explicitly. For example, the new sunspot demo uses Whittle by default.
- If you omit the likelihood, v2.0.0 uses Kalman for fewer than 500 samples in a single channel or fewer than 200 samples across multiple channels. It uses Whittle at or above those cutoffs.
- Whittle AIC in v2.0.0 uses the same Fourier bins, stride and endpoint weights as the fit and omits model-independent constants. Compare AIC across orders using the same data, likelihood, band and stride within one version.
- A frequency range selects the Fourier bins used for estimation. Fitted centers may lie outside that range. Smoothing uses all time samples.

## Find scripts and functions

| v1.0.0 | v2.0.0 |
| --- | --- |
| `demo_uni.m` | [examples/demo_lynx.m](../examples/demo_lynx.m) |
| `demo_multi.m` | [examples/demo_sunspot.m](../examples/demo_sunspot.m) |
| `twin_uni.m`, `twin_multi.m` | [examples/](../examples/) |
| Sample data in the package root | [examples/data/](../examples/data/) |
| `osc_decomp_uni`, `osc_decomp_multi` | Use `osc_decomp` for either input shape. |
| `osc_smooth` | Use `oscutil.osc_smooth(Y,fs,fit)` with a single fitted parameter row trimmed to the selected order. |
| `osc_ll_hess` | Choose `oscutil.kalman_ll_hess` or `oscutil.whittle_ll_hess` to match the fitted likelihood. |

## Analyses using the 2026 revisions before v2.0.0

The [June 5 revision](https://github.com/takeru-matsuda/osc_decomp/tree/c535885756b24dcabe94795a2ffad508035e95e5) and [November 4 revision](https://github.com/takeru-matsuda/osc_decomp/tree/a87d2157a3b2d00707c0ec4044ebca03d8edbef8) accepted an algorithm name as the fourth argument and scored Whittle fits using a time-domain likelihood. For example, replace `osc_decomp(y,fs,6,'quasi-newton_grad1','whittle')` with `osc_decomp(y,fs,6,'whittle','Solver','fminunc')` to request a quasi-Newton Whittle fit. In June, short records automatically used Kalman even if Whittle was requested. v2.0.0 honors the explicit choice.

The November EEG demo used Oz from 10 to 20 seconds of PhysioNet S001R02, the full band and orders 1 through 6. The current [Oz](../examples/demo_eeg_Oz.m) and [20-channel](../examples/demo_eeg_20ch.m) examples use the first 10 seconds of the recording, 1–40 Hz and orders 1 through 10. See the [EEG data notice](../examples/data/EEG_DATA_SOURCE.txt) and [reference guide](reference.md).
