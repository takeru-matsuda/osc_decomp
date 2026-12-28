% Single-channel analysis of the same EEG segment used in demo_eeg_20ch.
addpath(fileparts(fileparts(mfilename('fullpath'))),'-begin');
demo_timer = tic;
data = load(fullfile(fileparts(mfilename('fullpath')),'data','EEGExampleData_20ch_10s.mat'));
fs = data.fs;
y = data.eeg(strcmp(data.channel_labels,'Oz'),:);
y = y-mean(y);
MAX_OSC = 10;
frequency_range = [1 40]; % Hz, inclusive
likelihood_args = {'whittle',frequency_range};
fit_timer = tic;
[osc_param,osc_AIC,osc_mean,osc_cov,osc_phase] = osc_decomp(y,fs,MAX_OSC,likelihood_args{:});
[minAIC,K] = min(osc_AIC);
fit_seconds = toc(fit_timer);
disp(table((1:MAX_OSC)',osc_AIC(:),osc_AIC(:)-minAIC, ...
    'VariableNames',{'K','AIC','Delta_AIC'}));
fprintf('AIC selected K=%d. Fitting and selection took %.1f s.\n',K,fit_seconds);
param = osc_param(K,1:3*K+1);
osc_a = param(1:K);
osc_f = param(K+1:2*K);
osc_sigma2 = param(2*K+1:3*K);
osc_tau2 = param(end);
ci_timer = tic;
ci = hessian_intervals(y,fs,param,likelihood_args{:});
ci_seconds = toc(ci_timer);
freq_ci = ci.frequency;
fprintf('Estimated frequencies with approximate 95%% confidence intervals\n');
if ~isempty(ci.note)
    fprintf('%s\n',ci.note);
end
for k=1:K
    fprintf(' %s\n',format_confidence_interval(osc_f(k),freq_ci(k,:),'Hz'));
end
osc_plot(osc_mean,osc_cov,fs,K);
row_labels = compose("%.2f Hz",osc_f(:));
label_oscillator_traces(gcf,row_labels,[1/fs numel(y)/fs],'Time (s)','Smoothed Oz components (\muV)');
osc_phase_plot(osc_phase,osc_mean,osc_cov,fs,K);
% Show the first two seconds relative to the start of the selected segment.
label_oscillator_traces(gcf,row_labels,[0 2],'Time (s)','Oscillator phase at Oz (radians)');
osc_spectrum_plot(y,fs,osc_a,osc_f,osc_sigma2,osc_tau2,[], ...
    'FrequencyRange',frequency_range,'PeakLabel',@(f) sprintf('%.2f Hz',f));
xlabel('Frequency (Hz)');
ylabel('Power density (\muV^2 per rad/sample)');
title(sprintf('Eyes-closed EEG at Oz (K = %d)',K));
drawnow;
demo_seconds = toc(demo_timer);
