function osc_phase_plot(state,fs,conf,n_mc)
% OSC_PHASE_PLOT Plot phases and pointwise intervals for one fitted model.
% Use osc_phase_plot(state(K),fs) after selecting K, or osc_phase_plot(state,fs)
% for a fixed-order fit. The default coverage is approximately 68%.
    arguments
        state (1,1) struct
        fs (1,1) double
        conf (1,1) = erf(1/sqrt(2)) % one sigma
        n_mc (1,1) = 10^3
    end
    [K,T] = size(state.phase);
    phase_lower = zeros(1,T);
    phase_upper = zeros(1,T);
    seeds = randn(2,n_mc);
    figure
    for k=1:K
        pair = 2*k-1:2*k;
        for t=1:T
            tmp = oscutil.angle_conf_MC(state.mean(pair,t),state.cov(pair,pair,t),conf,seeds);
            phase_lower(t) = tmp(1);
            phase_upper(t) = tmp(2);
        end
        subplot(K,1,k),hold on
        oscutil.plot_phase_area((1:T)/fs,phase_lower,phase_upper,[.8,.8,.8]);
        oscutil.plot_phase_nocross((1:T)/fs,state.phase(k,1:T),'k-',2);
        xlim([1 T]/fs);
        set(gca,'FontSize',12);
        ax = gca;
        set(ax,'YTick',[-pi 0 pi]);
        set(ax,'YTickLabel',{'-3.14', '0', '3.14'});
    end
end
