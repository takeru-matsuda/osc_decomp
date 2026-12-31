addpath(fileparts(fileparts(mfilename('fullpath'))),'-begin');
load(fullfile(fileparts(mfilename('fullpath')),'data','CanadianLynxData.mat'));
y = log(lynx); % not necessary for neural data
y = y-mean(y);
fs = 1; % sampling frequency
K_max = 6;
likelihood_args = {'kalman'};
[param,AIC,state] = osc_decomp(y,fs,K_max,likelihood_args{:});
[AIC_min,K] = min(AIC);
print_aic_table(AIC);
fprintf('AIC selected K=%d.\n',K);
a = param(K).a;
f = param(K).f;
sigma2 = param(K).sigma2;
tau2 = param(K).tau2;
ci = hessian_intervals(y,fs,param(K),likelihood_args{:});
freq_ci = ci.frequency;
period_ci = ci.period;
fprintf('Estimated periods with approximate 95%% confidence intervals\n');
if ~isempty(ci.note)
    fprintf('%s\n',ci.note);
end
for k=1:K
    fprintf(' %s\n',format_confidence_interval(1/f(k),period_ci(k,:),'years'));
end
osc_plot(state(K),fs)
osc_phase_plot(state(K),fs)
osc_spectrum_plot(y,fs,a,f,sigma2,tau2,[], ...
    'PeakLabel',@(v) sprintf('%.2f years',1/v));
xlabel('Frequency (cycles/year)');
ylabel('Power density (log-count^2 per rad/sample)');
title(sprintf('Canadian lynx (K = %d)',K));
