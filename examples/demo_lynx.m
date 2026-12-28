addpath(fileparts(fileparts(mfilename('fullpath'))),'-begin');
load(fullfile(fileparts(mfilename('fullpath')),'data','CanadianLynxData.mat'));
y = log(lynx); % not necessary for neural data
y = y-mean(y);
fs = 1; % sampling frequency
MAX_OSC = 6;
likelihood_args = {'kalman'};
[osc_param,osc_AIC,osc_mean,osc_cov,osc_phase] = osc_decomp(y,fs,MAX_OSC,likelihood_args{:});
[minAIC,K] = min(osc_AIC);
print_aic_table(osc_AIC);
fprintf('AIC selected K=%d.\n',K);
osc_a = osc_param(K,1:K);
osc_f = osc_param(K,K+1:2*K);
osc_sigma2 = osc_param(K,2*K+1:3*K);
osc_tau2 = osc_param(K,3*K+1);
ci = hessian_intervals(y,fs,osc_param(K,1:3*K+1),likelihood_args{:});
freq_ci = ci.frequency;
period_ci = ci.period;
fprintf('Estimated periods with approximate 95%% confidence intervals\n');
if ~isempty(ci.note)
    fprintf('%s\n',ci.note);
end
for k=1:K
    fprintf(' %s\n',format_confidence_interval(1/osc_f(k),period_ci(k,:),'years'));
end
osc_plot(osc_mean,osc_cov,fs,K)
osc_phase_plot(osc_phase,osc_mean,osc_cov,fs,K)
osc_spectrum_plot(y,fs,osc_a,osc_f,osc_sigma2,osc_tau2,[], ...
    'PeakLabel',@(f) sprintf('%.2f years',1/f));
xlabel('Frequency (cycles/year)');
ylabel('Power density (log-count^2 per rad/sample)');
title(sprintf('Canadian lynx (K = %d)',K));
