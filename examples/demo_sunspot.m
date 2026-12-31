addpath(fileparts(fileparts(mfilename('fullpath'))),'-begin');
load(fullfile(fileparts(mfilename('fullpath')),'data','NorthSouthSunspotData.mat'));
Y = log(dat+1);
Y = Y-mean(Y,2)*ones(1,size(Y,2));
fs = 12;
J = size(Y,1);
T = size(Y,2);
K_max = 6;
likelihood_args = {'whittle'};
[param,AIC,state] = osc_decomp(Y,fs,K_max,likelihood_args{:});
[AIC_min,K] = min(AIC);
print_aic_table(AIC);
fprintf('AIC selected K=%d.\n',K);
a = param(K).a;
f = param(K).f;
sigma2 = param(K).sigma2;
c = param(K).c;
tau2 = param(K).tau2;
ci = hessian_intervals(Y,fs,param(K),likelihood_args{:});
freq_ci = ci.frequency;
period_ci = ci.period;
fprintf('Estimated periods with approximate 95%% confidence intervals\n');
if ~isempty(ci.note)
    fprintf('%s\n',ci.note);
end
for k=1:K
    fprintf(' %s\n',format_confidence_interval(1/f(k),period_ci(k,:),'years'));
end
phase_diff = ci.phase_estimate;
phase_ci = ci.phase;
time_lag = ci.lag_estimate;
lag_ci = ci.lag;
fprintf('Phase difference and time lag with approximate 95%% confidence intervals\n');
for k=1:K
    phase_label = format_confidence_interval(rad2deg(phase_diff(k)),rad2deg(phase_ci(k,:)),'deg','%.3g');
    reason = '';
    if all(phase_ci(k,:)==[0 2*pi])
        reason = 'the phase interval covers 0 to 360 degrees';
    elseif freq_ci(k,1)==0
        reason = 'the f interval includes zero';
    end
    lag_label = format_confidence_interval(time_lag(k),lag_ci(k,:),'years','%.3g',reason);
    fprintf(' phase lag %s; time lag %s\n',phase_label,lag_label);
end
fprintf('(Positive values indicate that the southern hemisphere lags the northern hemisphere.)\n');
% The first channel (north) sets the amplitude and phase reference.
period_labels = compose("%.2f yr",1./f(:));
time_limits = [1 T]/fs;
osc_plot(state(K),fs);
component_axes = label_oscillator_traces(gcf,period_labels,time_limits,'Time (years)', ...
    'Northern hemisphere sunspot components (log-count units)');
osc_phase_plot(state(K),fs);
phase_axes = label_oscillator_traces(gcf,period_labels,time_limits,'Time (years)', ...
    'Northern hemisphere oscillator phases (radians)');
set(phase_axes,'YTickLabel',{'-\pi','0','\pi'},'TickLabelInterpreter','tex');

hemispheres = ["Northern" "Southern"];
spectrum_axes = osc_spectrum_plot(Y,fs,a,f,sigma2,tau2,c, ...
    'PeakLabel',@(v) sprintf('%.2f years',1/v));
for j=1:J
    xlabel(spectrum_axes(j),'Frequency (cycles/year)');
    ylabel(spectrum_axes(j),'Power density (log-count^2 per rad/sample)');
    title(spectrum_axes(j),sprintf('%s hemisphere sunspots (K = %d)',hemispheres(j),K));
end
