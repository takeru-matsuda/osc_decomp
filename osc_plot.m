function osc_plot(state,fs,conf)
% OSC_PLOT Plot waveforms and pointwise intervals for one fitted model.
% Use osc_plot(state(K),fs) after selecting K, or osc_plot(state,fs)
% for a fixed-order fit. The default coverage is approximately 68%.
    arguments
        state (1,1) struct
        fs (1,1) double
        conf (1,1) = erf(1/sqrt(2)) % one sigma
    end
    z = sqrt(2)*erfcinv(1-conf);
    figure
    [K,T] = size(state.phase);
    for k=1:K
        subplot(K,1,k),hold on
        row = 2*k-1;
        waveform = state.mean(row,:);
        std_bar = reshape(sqrt(state.cov(row,row,:)),1,T);
        xx = [(1:T)/fs (T:-1:1)/fs]';
        yy = [waveform-z*std_bar waveform(T:-1:1)+z*std_bar(T:-1:1)]';
        fill(xx,yy,[.8,.8,.8],'EdgeColor','none');
        plot((1:T)/fs,waveform,'k-');
        xlim([1 T]/fs);
        set(gca,'FontSize',12);
    end
end
