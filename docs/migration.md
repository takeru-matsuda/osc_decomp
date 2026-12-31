# Upgrading OSC-DECOMP

## Moving from v2.1.0

The fitting arguments and the numeric AIC vector are unchanged. Update the output list to `[param,AIC,state]`. The first and third outputs are structure arrays, each with one element per model. A script that previously requested three outputs now receives a structure array in place of the numeric state means. Calls requesting four or five outputs will fail.

```matlab
[param,AIC,state] = osc_decomp(Y,fs,K_max);
[~,K] = min(AIC);
f = param(K).f;
waveform = state(K).mean(1:2:end,:);
phase = state(K).phase;
```

Requesting just `[param,AIC]` still skips smoothing. Requesting `state` computes the means, covariances, and phases for every fitted order. This can cost more than requesting only means in v2.1.0. Each model now stores only its own state dimensions, with no zero padding.

### Parameters

For `J` observed variables, replace column indexing with field access. Each structure contains exactly the parameters of its model.

| v2.1.0 matrix | Current structure | Meaning |
| --- | --- | --- |
| `param(K,1:K)` | `param(K).a` | Damping factors |
| `param(K,K+1:2*K)` | `param(K).f` | Center frequencies |
| `param(K,2*K+1:3*K)` | `param(K).sigma2` | Innovation variances |
| `param(K,3*K+1:(2*J+1)*K)` | `param(K).c` | `2*(J-1) × K` loading matrix, one column per oscillator |
| `param(K,(2*J+1)*K+1)` | `param(K).tau2` | Observation noise variance |

To convert the loading coefficients from a saved v2.1.0 matrix `old_param`, use `c = reshape(old_param(K,3*K+1:(2*J+1)*K),2*(J-1),K)`. For a univariate series, the result is an empty `0 × K` matrix.

### Smoothed states and plots

The examples below use `state_mean`, `state_cov`, and `phase` for outputs three through five of v2.1.0.

| v2.1.0 | Current call or field |
| --- | --- |
| `state_mean(1:2*K,:,K)` | `state(K).mean` |
| `state_cov(1:2*K,1:2*K,:,K)` | `state(K).cov` |
| `phase(1:K,:,K)` | `state(K).phase` |
| `osc_plot(state_mean,state_cov,fs,K)` | `osc_plot(state(K),fs)` |
| `osc_phase_plot(phase,state_mean,state_cov,fs,K)` | `osc_phase_plot(state(K),fs)` |

With `'FixedOrder',true`, use `param.f`, `state.mean`, `state.cov`, and `state.phase` directly. Pass `state` to the plot functions. Both structures are scalar for any requested order.

Pass a single model to `oscutil.osc_smooth`, `oscutil.kalman_ll_hess`, and `oscutil.whittle_ll_hess`. Replace the trimmed parameter row with `param(K)` or the fixed-order scalar `param`. The spectrum plot still takes separate arguments in the order `Y,fs,a,f,sigma2,tau2,c`. Pass the loading matrix directly as `c`.

To compare with a saved v2.1.0 parameter row, use `p = param(K)` and concatenate `[p.a p.f p.sigma2 p.c(:).' p.tau2]`. Compare only the fitted entries, excluding any trailing padding. To run older scripts unchanged, use the [v2.1.0 archive](https://github.com/takeru-matsuda/osc_decomp/tree/v2.1.0).

## Variable names in the examples

If you use variables left in the MATLAB workspace by a demo, update those references as follows.

| v2.1.0 examples | Current examples |
| --- | --- |
| `MAX_OSC` | `K_max` |
| `osc_param`, `osc_AIC` | `param`, `AIC` |
| `osc_mean`, `osc_cov`, `osc_phase` | `state(K).mean`, `state(K).cov`, `state(K).phase` for the selected model |
| `minAIC` | `AIC_min` |
| `osc_a`, `osc_f` | `param(K).a`, `param(K).f` |
| `osc_sigma2`, `osc_tau2` | `param(K).sigma2`, `param(K).tau2` |
| `osc_c` | `param(K).c` |
| `param` in the two EEG demos | `param(K)` |

In the simulation examples, `f` contains the frequencies used to generate the data and `param(K).f` contains their estimates.

## Changes since v2.0.0

For a full-band Whittle fit with stride 1, the current code evaluates the stationary Gaussian log likelihood at each Whittle estimate using a Kalman filter. This changes the AIC scale and can change the selected order. There is no second optimization. The Whittle Hessian still describes the fit. Restricted frequency ranges and strides greater than one retain the fitted-bin Whittle score. To reproduce a published v2.0.0 analysis, use the [v2.0.0 archive](https://github.com/takeru-matsuda/osc_decomp/tree/v2.0.0).

## Moving from v1.0.0 to v2.0.0

The [v1.0.0 archive](https://github.com/takeru-matsuda/osc_decomp/tree/7e8e0665eacae9f3db37637e606a07657b3f5d08) preserves the May 27, 2022 snapshot (`7e8e066`), including `detail.pdf`, the original demos and their data. To reproduce an analysis, use the code and data from the revision used for that analysis.

Install v2.0.0 in a clean folder. Remove older copies from the MATLAB path and add only the new package root. Use `which osc_decomp -all` to confirm which copy MATLAB will run.

## Update fitting calls

Calls such as `osc_decomp(Y,fs)` and `osc_decomp(Y,fs,K_max)` still work for supported inputs. The five outputs kept their order in v2.0.0. For the current interface, see [Moving from v2.1.0](#moving-from-v210). Use one row per variable, with at least `max(32,size(Y,1))` observations per variable.

In v1.0.0, the fourth argument set the maximum AR or VAR order for initialization. The fifth and sixth arguments selected the optimizer and gradient option. In v2.0.0, initialization uses multitaper spectra. The fourth argument selects the likelihood. The optional fifth and sixth arguments specify the frequency range and Fourier-bin stride for Whittle fitting.

```matlab
% v1.0.0 example
% [param,AIC] = osc_decomp(Y,fs,6,20,'quasi-newton',true);

% v2.0.0 with the time-domain likelihood and quasi-Newton solver
[param,AIC] = osc_decomp(Y,fs,6,'kalman','Solver','fminunc');
```

The new default solver is `fmincon`. Both solvers use analytic gradients. Changes in initialization, parameterization and optimization can affect the estimates even when both versions use the same likelihood.

## Choose the likelihood and compare orders

- The v1.0.0 demos fit the time-domain model. To keep that likelihood in v2.0.0, request `'kalman'` explicitly. For example, the new sunspot demo uses Whittle by default.
- If you omit the likelihood, v2.0.0 uses Kalman for fewer than 500 samples for a univariate series or fewer than 200 samples for a multivariate series. It uses Whittle at or above those cutoffs.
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
| `osc_smooth` | In v2.0.0, pass a trimmed parameter row to `oscutil.osc_smooth`. In the current version, use `oscutil.osc_smooth(Y,fs,param(K))`. |
| `osc_ll_hess` | Choose `oscutil.kalman_ll_hess` or `oscutil.whittle_ll_hess` to match the fitted likelihood. |

## Analyses using the 2026 revisions before v2.0.0

The [June 5 revision](https://github.com/takeru-matsuda/osc_decomp/tree/c535885756b24dcabe94795a2ffad508035e95e5) and [November 4 revision](https://github.com/takeru-matsuda/osc_decomp/tree/a87d2157a3b2d00707c0ec4044ebca03d8edbef8) accepted an algorithm name as the fourth argument and scored Whittle fits using a time-domain likelihood. For example, replace `osc_decomp(y,fs,6,'quasi-newton_grad1','whittle')` with `osc_decomp(y,fs,6,'whittle','Solver','fminunc')` to request a quasi-Newton Whittle fit. In June, short records automatically used Kalman even if Whittle was requested. v2.0.0 honors the explicit choice.

The November EEG demo used Oz from 10 to 20 seconds of PhysioNet S001R02, the full band and orders 1 through 6. The current [Oz](../examples/demo_eeg_Oz.m) and [20-channel](../examples/demo_eeg_20ch.m) examples use the first 10 seconds of the recording, 1–40 Hz and orders 1 through 10. See the [EEG data notice](../examples/data/EEG_DATA_SOURCE.txt) and [reference guide](reference.md).
