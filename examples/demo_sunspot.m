addpath(fileparts(fileparts(mfilename('fullpath'))),'-begin');
load(fullfile(fileparts(mfilename('fullpath')),'data','NorthSouthSunspotData.mat'));
Y = log(dat+1);
Y = Y-mean(Y,2)*ones(1,size(Y,2));
fs = 12;
J = size(Y,1);
T = size(Y,2);
MAX_OSC = 6;
likelihood_args = {'whittle'};
[osc_param,osc_AIC,osc_mean,osc_cov,osc_phase] = osc_decomp(Y,fs,MAX_OSC,likelihood_args{:});
[minAIC,K] = min(osc_AIC);
print_aic_table(osc_AIC);
fprintf('AIC selected K=%d.\n',K);
osc_a = osc_param(K,1:K);
osc_f = osc_param(K,K+1:2*K);
osc_sigma2 = osc_param(K,2*K+1:3*K);
osc_c = osc_param(K,3*K+1:(2*J+1)*K);
osc_tau2 = osc_param(K,(2*J+1)*K+1);
ci = hessian_intervals(Y,fs,osc_param(K,1:(2*J+1)*K+1),likelihood_args{:});
freq_ci = ci.frequency;
period_ci = ci.period;
fprintf('Estimated periods with approximate 95%% confidence intervals\n');
if ~isempty(ci.note)
    fprintf('%s\n',ci.note);
end
for k=1:K
    fprintf(' %s\n',format_confidence_interval(1/osc_f(k),period_ci(k,:),'years'));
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
        reason = 'the frequency interval includes zero';
    end
    lag_label = format_confidence_interval(time_lag(k),lag_ci(k,:),'years','%.3g',reason);
    fprintf(' phase lag %s; time lag %s\n',phase_label,lag_label);
end
fprintf('(Positive values indicate that the southern hemisphere lags the northern hemisphere.)\n');
% The first channel (north) sets the amplitude and phase reference.
period_labels = compose("%.2f yr",1./osc_f(:));
time_limits = [1 T]/fs;
osc_plot(osc_mean,osc_cov,fs,K);
component_axes = label_oscillator_traces(gcf,period_labels,time_limits,'Time (years)', ...
    'Northern hemisphere sunspot components (log-count units)');
osc_phase_plot(osc_phase,osc_mean,osc_cov,fs,K);
phase_axes = label_oscillator_traces(gcf,period_labels,time_limits,'Time (years)', ...
    'Northern hemisphere oscillator phases (radians)');
set(phase_axes,'YTickLabel',{'-\pi','0','\pi'},'TickLabelInterpreter','tex');

hemispheres = ["Northern" "Southern"];
spectrum_axes = osc_spectrum_plot(Y,fs,osc_a,osc_f,osc_sigma2,osc_tau2,osc_c, ...
    'PeakLabel',@(f) sprintf('%.2f years',1/f));
for j=1:J
    xlabel(spectrum_axes(j),'Frequency (cycles/year)');
    ylabel(spectrum_axes(j),'Power density (log-count^2 per rad/sample)');
    title(spectrum_axes(j),sprintf('%s hemisphere sunspots (K = %d)',hemispheres(j),K));
end
