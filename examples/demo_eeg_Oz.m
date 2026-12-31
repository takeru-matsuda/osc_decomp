% Single-channel analysis of the same EEG segment used in demo_eeg_20ch.
addpath(fileparts(fileparts(mfilename('fullpath'))),'-begin');
demo_timer = tic;
data = load(fullfile(fileparts(mfilename('fullpath')),'data','EEGExampleData_20ch_10s.mat'));
fs = data.fs;
y = data.eeg(strcmp(data.channel_labels,'Oz'),:);
y = y-mean(y);
K_max = 10;
frequency_range = [1 40]; % Hz, inclusive
likelihood_args = {'whittle',frequency_range};
fit_timer = tic;
[param,AIC,state] = osc_decomp(y,fs,K_max,likelihood_args{:});
[AIC_min,K] = min(AIC);
fit_seconds = toc(fit_timer);
disp(table((1:K_max)',AIC(:),AIC(:)-AIC_min, ...
    'VariableNames',{'K','AIC','Delta_AIC'}));
fprintf('AIC selected K=%d. Fitting and selection took %.1f s.\n',K,fit_seconds);
a = param(K).a;
f = param(K).f;
sigma2 = param(K).sigma2;
tau2 = param(K).tau2;
ci_timer = tic;
ci = hessian_intervals(y,fs,param(K),likelihood_args{:});
ci_seconds = toc(ci_timer);
freq_ci = ci.frequency;
fprintf('Estimated frequencies with approximate 95%% confidence intervals\n');
if ~isempty(ci.note)
    fprintf('%s\n',ci.note);
end
for k=1:K
    fprintf(' %s\n',format_confidence_interval(f(k),freq_ci(k,:),'Hz'));
end
osc_plot(state(K),fs);
row_labels = compose("%.2f Hz",f(:));
label_oscillator_traces(gcf,row_labels,[1/fs numel(y)/fs],'Time (s)','Smoothed Oz components (\muV)');
osc_phase_plot(state(K),fs);
% Show the first two seconds relative to the start of the selected segment.
label_oscillator_traces(gcf,row_labels,[0 2],'Time (s)','Oscillator phase at Oz (radians)');
osc_spectrum_plot(y,fs,a,f,sigma2,tau2,[], ...
    'FrequencyRange',frequency_range,'PeakLabel',@(v) sprintf('%.2f Hz',v));
xlabel('Frequency (Hz)');
ylabel('Power density (\muV^2 per rad/sample)');
title(sprintf('Eyes-closed EEG at Oz (K = %d)',K));
drawnow;
demo_seconds = toc(demo_timer);
