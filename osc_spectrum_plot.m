function spectrum_axes = osc_spectrum_plot(Y,fs,osc_a,osc_f,osc_sigma2,osc_tau2,osc_c,options)
% OSC_SPECTRUM_PLOT Compare the observed periodogram and the fitted spectrum.
% Input:
%    Y:             Time series (1 x T, or J channels x T)
%    fs:            Sampling frequency (scalar); frequencies use its units
%    osc_a:         Damping factors (1 x K)
%    osc_f:         Frequencies (1 x K)
%    osc_sigma2:    Innovation variances (1 x K)
%    osc_tau2:      Observation noise variance (scalar)
%    osc_c:         Loading pairs for channels 2..J, [] for one channel
%    'FrequencyRange': Display limits, default = [0 fs/2]
%    'ShowComponents': Also draw individual oscillators and white noise, default = false
%    'PeakLabel':   Function that formats a fitted center frequency
%
% Output:
%    spectrum_axes: One axes handle per channel, in row order (optional)
%
% Plots one figure per channel. Density is per radian/sample on a logarithmic axis.
% Example: osc_spectrum_plot(y,fs,a,f,sigma2,tau2,[], ...
%              'FrequencyRange',[0 40],'ShowComponents',true)
    arguments
        Y
        fs (1,1) double {mustBeFinite,mustBePositive}
        osc_a
        osc_f
        osc_sigma2
        osc_tau2
        osc_c {mustBeNumeric} = []
        options.FrequencyRange (1,2) double {mustBeFinite} = [0 fs/2]
        options.ShowComponents (1,1) logical = false
        options.PeakLabel (1,1) function_handle = @(f) sprintf('%.4g',f)
    end
    limits = options.FrequencyRange;
    if limits(1)<0 || limits(1)>=limits(2) || limits(2)>fs/2
        error('osc_spectrum_plot:FrequencyRange','Require 0 <= lower < upper <= fs/2.');
    end
    [J,T] = size(Y);
    K = numel(osc_a);
    H = oscutil.osc_observation_matrix(osc_c,J,K);
    bins = 1:floor(T/2);
    observed_freq = bins*fs/T;
    in_view = observed_freq>=limits(1) & observed_freq<=limits(2);
    observed_freq = observed_freq(in_view);
    fourier = fft(Y,[],2);
    periodogram = abs(fourier(:,bins(in_view)+1)).^2/(2*pi*T);

    % Sample at the fitted centers and on their damping scale to resolve sharp peaks.
    centers = osc_f(:);
    visible = find(centers>0 & centers>=limits(1) & centers<=limits(2));
    width = (1-osc_a(:))*fs/(2*pi);
    near_center = centers+width.*[-16 -8 -4 -2 -1 -0.5 0 0.5 1 2 4 8 16];
    detail = near_center(near_center>=limits(1) & near_center<=limits(2));
    model_freq = unique([linspace(limits(1),limits(2),1601), detail(:)']);
    [~,center_bin] = ismember(centers(visible),model_freq);
    omega = 2*pi*model_freq/fs;
    noise = osc_tau2/(2*pi);
    if nargout>0
        spectrum_axes = gobjects(J,1);
    end

    for j=1:J
        components = zeros(K,numel(model_freq));
        for k=1:K
            loading = H(j,2*k-1:2*k);
            S = oscutil.osc_component_spectrum(osc_a(k),2*pi*osc_f(k)/fs,loading,omega);
            components(k,:) = osc_sigma2(k)*reshape(real(S),1,[]);
        end
        fitted = sum(components,1)+noise;

        fig = figure('Color','w');
        ax = axes('Parent',fig);
        if nargout>0
            spectrum_axes(j) = ax;
        end
        hold(ax,'on');
        ax.YScale = 'log';
        observed_line = gobjects(1,0);
        if ~isempty(observed_freq)
            observed_line = plot(ax,observed_freq,periodogram(j,:),'Color',[0.60 0.66 0.72], ...
                'LineWidth',0.85,'DisplayName','Observed periodogram');
            if isscalar(observed_freq)
                observed_line.Marker = '.';
            end
        end
        if options.ShowComponents
            component_lines = plot(ax,model_freq,components.','--','Color',[0.38 0.57 0.57], ...
                'LineWidth',0.9,'DisplayName','Oscillator components');
            noise_line = plot(ax,limits,[noise noise],':','Color',[0.47 0.40 0.35], ...
                'LineWidth',1.3,'DisplayName','Observation noise');
        end
        fit_line = plot(ax,model_freq,fitted,'Color',[0 0.32 0.55], ...
            'LineWidth',2,'DisplayName','Fitted spectrum');
        if ~isempty(visible)
            strength = components(sub2ind(size(components),visible,center_bin));
            [strongest,idx] = max(strength);
            if strongest>0
                bin = center_bin(idx);
                f = model_freq(bin);
                plot(ax,f,fitted(bin),'o','MarkerSize',6,'MarkerEdgeColor','w', ...
                    'MarkerFaceColor',[0.72 0.25 0.11]);
                offset = 0.015*diff(limits);
                align = 'left';
                if f>mean(limits)
                    offset = -offset;
                    align = 'right';
                end
                text(ax,f+offset,fitted(bin),options.PeakLabel(f), ...
                    'HorizontalAlignment',align,'VerticalAlignment','bottom', ...
                    'Color',[0.56 0.17 0.06],'FontWeight','bold');
            end
        end
        xlim(ax,limits);
        ax.Box = 'off';
        ax.TickDir = 'out';
        ax.FontSize = 12;
        ax.YGrid = 'on';
        ax.GridAlpha = 0.12;
        xlabel(ax,'Frequency (cycles per unit time)');
        ylabel(ax,'Power density (per rad/sample)');
        if J>1
            title(ax,sprintf('Channel %d',j));
        end
        entries = [observed_line fit_line];
        if options.ShowComponents
            entries = [entries component_lines(1) noise_line];
        end
        legend(ax,entries,'Location','southoutside','NumColumns',2,'Box','off');
    end
end
