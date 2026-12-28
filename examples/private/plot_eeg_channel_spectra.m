function plot_eeg_channel_spectra(Y,fs,labels,band,a,f,sigma2,tau2,gain)
% Marginal spectra from the same joint fit. Density is one-sided per Hz.
    [J,T] = size(Y);
    bins = oscutil.osc_frequency_bins(T,fs,band,1,'whittle');
    hz = (bins-1)*fs/T;
    Z = fft(Y,[],2);
    observed = 2*abs(Z(:,bins)).^2/(T*fs);
    grid_hz = unique([hz f(f>=band(1) & f<=band(2))]);
    shape = zeros(numel(f),numel(grid_hz));
    for k=1:numel(f)
        S = oscutil.osc_component_spectrum(a(k),2*pi*f(k)/fs,[1 0],2*pi*grid_hz/fs);
        shape(k,:) = reshape(real(S),1,[])*sigma2(k)*4*pi/fs;
    end
    fitted = gain.^2*shape + 2*tau2/fs;
    figure('Color','w','Position',[60 60 1100 740]);
    tiles = tiledlayout(4,5,'TileSpacing','compact','Padding','compact');
    panels = gobjects(J,1);
    for j=1:J
        ax = nexttile(tiles);
        panels(j) = ax;
        p = semilogy(ax,hz,observed(j,:),'.','Color',[.68 .71 .75],'MarkerSize',2);
        hold(ax,'on');
        q = semilogy(ax,grid_hz,fitted(j,:),'Color',[0 .33 .44],'LineWidth',1.3);
        xlim(ax,band);
        ax.Box = 'off';
        ax.TickDir = 'out';
        title(ax,labels{j});
    end
    linkaxes(panels,'xy');
    xlabel(tiles,'Frequency (Hz)');
    ylabel(tiles,'One-sided PSD (\muV^2/Hz)');
    title(tiles,sprintf('Eyes-closed EEG: joint fit across %d electrodes (K = %d)',J,numel(f)));
    lg = legend(ax,[p q],{'Observed periodogram','Joint model'},'Orientation','horizontal','Box','off');
    lg.Layout.Tile = 'south';
end
