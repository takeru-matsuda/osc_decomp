% Joint oscillator decomposition of 20 scalp electrodes, including Oz.
addpath(fileparts(fileparts(mfilename('fullpath'))),'-begin');
demo_timer = tic;
data = load(fullfile(fileparts(mfilename('fullpath')),'data','EEGExampleData_20ch_10s.mat'));
fs = data.fs;
Y = data.eeg-mean(data.eeg,2);
channel_labels = data.channel_labels;
MAX_OSC = 10;
frequency_range = [1 40]; % Hz, inclusive
fit_timer = tic;
[osc_param,osc_AIC,osc_mean,osc_cov,osc_phase] = osc_decomp(Y,fs,MAX_OSC,'whittle',frequency_range);
[minAIC,K] = min(osc_AIC);
fit_seconds = toc(fit_timer);
disp(table((1:MAX_OSC)',osc_AIC(:),osc_AIC(:)-minAIC, ...
    'VariableNames',{'K','AIC','Delta_AIC'}));
fprintf('K=%d has the lowest AIC among the tested orders (K=1 to %d).\n',K,MAX_OSC);
if K == MAX_OSC
    fprintf('This minimum is at the upper limit of the search.\n');
end
fprintf('Fitting and selection took %.1f s.\n',fit_seconds);
param = osc_param(K,1:(2*size(Y,1)+1)*K+1);
osc_a = param(1:K);
osc_f = param(K+(1:K));
osc_sigma2 = param(2*K+(1:K));
osc_tau2 = param(end);
H = oscutil.osc_observation_matrix(param(3*K+1:end-1),size(Y,1),K);
gain = hypot(H(:,1:2:end),H(:,2:2:end));
% Integrate each underlying component spectrum over the fitted band. This
% includes in-band power from oscillators whose centers lie outside it.
w = 2*pi*frequency_range(:)/fs;
theta = 2*pi*osc_f/fs;
integral_kernel = @(x) 2*atan2((1+osc_a).*sin(x/2),(1-osc_a).*cos(x/2));
band_fraction = diff(integral_kernel(w-theta)+integral_kernel(w+theta),1,1)/(2*pi);
component_rms = gain.*sqrt(band_fraction.*osc_sigma2./((1-osc_a).*(1+osc_a)));
[largest_rms,electrode] = max(component_rms,[],1);
disp(table((1:K)',osc_f',channel_labels(electrode)',largest_rms', ...
    'VariableNames',{'Oscillator','Frequency_Hz','Max_RMS_electrode','Band_RMS_uV'}));

figure('Color','w');
imagesc(component_rms);
xticks(1:K);
xticklabels(compose('%.2f',osc_f));
yticks(1:numel(channel_labels));
yticklabels(channel_labels);
xlabel('Oscillator center frequency (Hz)');
ylabel('Electrode');
cb = colorbar;
ylabel(cb,'1–40 Hz component RMS (\muV)');
title(sprintf('Eyes-closed EEG: oscillator amplitude by electrode (K = %d)',K));
plot_eeg_channel_spectra(Y,fs,channel_labels,frequency_range,osc_a,osc_f, ...
    osc_sigma2,osc_tau2,gain);
drawnow;
demo_seconds = toc(demo_timer);
fprintf('Total demo time: %.1f s.\n',demo_seconds);
