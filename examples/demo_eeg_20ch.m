% Joint oscillator decomposition of 20 scalp electrodes, including Oz.
addpath(fileparts(fileparts(mfilename('fullpath'))),'-begin');
demo_timer = tic;
data = load(fullfile(fileparts(mfilename('fullpath')),'data','EEGExampleData_20ch_10s.mat'));
fs = data.fs;
Y = data.eeg-mean(data.eeg,2);
channel_labels = data.channel_labels;
K_max = 10;
frequency_range = [1 40]; % Hz, inclusive
fit_timer = tic;
[param,AIC,state] = osc_decomp(Y,fs,K_max,'whittle',frequency_range);
[AIC_min,K] = min(AIC);
fit_seconds = toc(fit_timer);
disp(table((1:K_max)',AIC(:),AIC(:)-AIC_min, ...
    'VariableNames',{'K','AIC','Delta_AIC'}));
fprintf('K=%d has the lowest AIC among the tested orders (K=1 to %d).\n',K,K_max);
if K == K_max
    fprintf('This minimum is at the upper limit of the search.\n');
end
fprintf('Fitting and selection took %.1f s.\n',fit_seconds);
a = param(K).a;
f = param(K).f;
sigma2 = param(K).sigma2;
c = param(K).c;
tau2 = param(K).tau2;
H = oscutil.osc_observation_matrix(c,size(Y,1),K);
gain = hypot(H(:,1:2:end),H(:,2:2:end));
% Integrate each underlying component spectrum over the fitted band. This
% includes in-band power from oscillators whose centers lie outside it.
w = 2*pi*frequency_range(:)/fs;
theta = 2*pi*f/fs;
integral_kernel = @(x) 2*atan2((1+a).*sin(x/2),(1-a).*cos(x/2));
band_fraction = diff(integral_kernel(w-theta)+integral_kernel(w+theta),1,1)/(2*pi);
component_rms = gain.*sqrt(band_fraction.*sigma2./((1-a).*(1+a)));
[largest_rms,electrode] = max(component_rms,[],1);
disp(table((1:K)',f',channel_labels(electrode)',largest_rms', ...
    'VariableNames',{'Oscillator','Frequency_Hz','Max_RMS_electrode','Band_RMS_uV'}));

figure('Color','w');
imagesc(component_rms);
xticks(1:K);
xticklabels(compose('%.2f',f));
yticks(1:numel(channel_labels));
yticklabels(channel_labels);
xlabel('Oscillator center frequency (Hz)');
ylabel('Electrode');
cb = colorbar;
ylabel(cb,'1–40 Hz component RMS (\muV)');
title(sprintf('Eyes-closed EEG: oscillator amplitude by electrode (K = %d)',K));
plot_eeg_channel_spectra(Y,fs,channel_labels,frequency_range,a,f, ...
    sigma2,tau2,gain);
drawnow;
demo_seconds = toc(demo_timer);
fprintf('Total demo time: %.1f s.\n',demo_seconds);
