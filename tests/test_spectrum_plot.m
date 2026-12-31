function test_spectrum_plot
% Check frequency bins, density units, and per-channel component labels.
    fs = 40;
    T = 31;
    n = 0:T-1;
    y = cos(2*pi*3*n/T)+0.3*sin(2*pi*7*n/T);
    original_visibility = get(groot,'DefaultFigureVisible');
    figures_before = findall(groot,'Type','figure');
    cleanup = onCleanup(@() restore_figures(figures_before,original_visibility));
    set(groot,'DefaultFigureVisible','off');

    a = [0.9 0.9];
    f = [4 12];
    sigma2 = [1 0.2];
    tau2 = 0.3;
    channel_axes = osc_spectrum_plot([y;2*y],fs,a,f,sigma2,tau2,[0 5;0 0],'ShowComponents',true);
    figures = setdiff(findall(groot,'Type','figure'),figures_before);
    assert(numel(figures)==2);
    for fig=figures(:)'
        ax = fig.CurrentAxes;
        channel = sscanf(ax.Title.String,'Channel %d');
        assert(channel_axes(channel)==ax);
        observed = findobj(ax,'DisplayName','Observed periodogram');
        fitted = findobj(ax,'DisplayName','Fitted spectrum');
        parts = findobj(ax,'DisplayName','Oscillator components');
        noise = findobj(ax,'DisplayName','Observation noise');
        assert(numel(parts)==2 && strcmp(ax.YScale,'log'));
        expected_freq = (1:floor(T/2))*fs/T;
        assert(isequal(observed.XData,expected_freq));
        dft = channel*y*exp(-2i*pi*n'*(1:floor(T/2))/T);
        assert(max(abs(observed.YData-abs(dft).^2/(2*pi*T)))<1e-12);
        assert(all(noise.YData == tau2/(2*pi)));
        assert(max(abs(fitted.YData - (parts(1).YData+parts(2).YData+noise.YData(1))))<1e-12);
        marker = findobj(ax,'Type','line','Marker','o');
        assert(marker.XData==f(channel));
    end

    % An even record includes Nyquist. The default view has two legend entries.
    osc_spectrum_plot([y 0],fs,a,f,sigma2,tau2);
    ax = gca;
    observed = findobj(ax,'DisplayName','Observed periodogram');
    assert(observed.XData(end)==fs/2 && numel(ax.Legend.String)==2);
    % This interval includes a center but no observed Fourier bin.
    osc_spectrum_plot(y,fs,a,f,sigma2,tau2,[],'FrequencyRange',[11.99 12.01], ...
        'PeakLabel',@(v) sprintf('%.2f years',1/v));
    ax = gca;
    observed = findobj(ax,'DisplayName','Observed periodogram');
    assert(isempty(observed) && isequal(ax.XLim,[11.99 12.01]));
    assert(~isempty(findobj(ax,'Type','text','String','0.08 years')));
    disp('PASS: spectrum plot bins, units, channel loadings, component overlays and zoom.');
end

function restore_figures(original,visibility)
    close(setdiff(findall(groot,'Type','figure'),original));
    set(groot,'DefaultFigureVisible',visibility);
end
