function []=osc_phase_plot(osc_phase,osc_mean,osc_cov,fs,K,conf,nmc)
    arguments
        osc_phase
        osc_mean
        osc_cov
        fs (1,1) double
        K (1,1) {mustBeInteger(K),mustBePositive(K)}
        conf (1,1) = erf(1/sqrt(2)) % one sigma
        nmc (1,1) = 10^3;
    end
    T = size(osc_mean,2);
    model = K;
    if size(osc_mean,3)==1, model=1; end
    lphase = zeros(1,T);
    uphase = zeros(1,T);
    seeds = randn(2,nmc);
    figure
    for k=1:K
        for t=1:T
            tmp = oscutil.angle_conf_MC(osc_mean(2*k-1:2*k,t,model),osc_cov(2*k-1:2*k,2*k-1:2*k,t,model),conf,seeds);
            lphase(t) = tmp(1);
            uphase(t) = tmp(2);
        end
        subplot(K,1,k),hold on
        oscutil.plot_phase_area((1:T)/fs,lphase,uphase,[.8,.8,.8]);
        oscutil.plot_phase_nocross((1:T)/fs,osc_phase(k,1:T,model),'k-',2);
        xlim([1 T]/fs);
        set(gca,'FontSize',12);
        ax = gca;
        set(ax,'YTick',[-pi 0 pi]);
        set(ax,'YTickLabel',{'-3.14', '0', '3.14'});
    end
end
