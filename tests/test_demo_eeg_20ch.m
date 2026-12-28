function test_demo_eeg_20ch
% End-to-end fit on the bundled 20-electrode recording.
    root = fileparts(fileparts(mfilename('fullpath')));
    visibility = get(groot,'defaultFigureVisible');
    original = findall(groot,'Type','figure');
    cleanup = onCleanup(@() restore_figures(visibility,original));
    set(groot,'defaultFigureVisible','off');
    run(fullfile(root,'examples','demo_eeg_20ch.m'));
    assert(isequal(size(Y),[20 1600]) && numel(unique(channel_labels))==20);
    [J,T] = size(Y);
    assert(MAX_OSC==10 && isequal(size(osc_param),[MAX_OSC,(2*J+1)*MAX_OSC+1]));
    assert(numel(osc_AIC)==MAX_OSC && all(isfinite(osc_AIC)));
    [expected_AIC,expected_K] = min(osc_AIC);
    assert(K==expected_K && minAIC==expected_AIC);
    assert(isequal(param,osc_param(K,1:(2*J+1)*K+1)));
    assert(isequal([osc_a,osc_f,osc_sigma2],param(1:3*K)) && osc_tau2==param(end));
    assert(isequal(H,oscutil.osc_observation_matrix(param(3*K+1:end-1),J,K)));
    assert(fit_seconds>0 && demo_seconds>=fit_seconds);
    assert(isequal(size(component_rms),[20 K]) && all(isfinite(component_rms(:))));
    assert(all(band_fraction>0 & band_fraction<=1));
    % Independently integrate each PSD in Hz for the reference electrode.
    for k=1:K
        power = @(f) osc_sigma2(k)/fs*(1./((1-osc_a(k))^2+4*osc_a(k)*sin(pi*(f-osc_f(k))/fs).^2) ...
            +1./((1-osc_a(k))^2+4*osc_a(k)*sin(pi*(f+osc_f(k))/fs).^2));
        peak = osc_f(k);
        split = peak(peak>frequency_range(1) & peak<frequency_range(2));
        ref = integral(power,frequency_range(1),frequency_range(2),'Waypoints',split);
        assert(abs(component_rms(1,k)^2-ref)<1e-6*max(1,ref));
    end
    assert(isequal(size(osc_cov),[2*MAX_OSC 2*MAX_OSC T MAX_OSC]));
    assert(isequal(size(osc_mean),[2*MAX_OSC T MAX_OSC]) && isequal(size(osc_phase),[MAX_OSC T MAX_OSC]));
    assert(numel(setdiff(findall(groot,'Type','figure'),original))==2);
    assert(isequal(size(data.eeg),[20 1600]) && fs==160);
    assert(isequal(data.metadata.range_seconds_half_open,[0 10]));
    assert(isequal(Y,data.eeg-mean(data.eeg,2)));

    % Reconstruct the spatial spectra of every candidate and verify its in-band AIC.
    bins = oscutil.osc_frequency_bins(T,fs,frequency_range,1,'whittle');
    assert(isequal(frequency_range,[1 40]) && numel(bins)==391);
    omega = 2*pi*(bins-1)/T;
    Z = fft(Y,[],2)/sqrt(T);
    for order=1:MAX_OSC
        row = osc_param(order,1:(2*J+1)*order+1);
        Hk = oscutil.osc_observation_matrix(row(3*order+1:end-1),J,order);
        S = repmat(row(end)*eye(J),1,1,numel(bins));
        for k=1:order
            S = S+2*pi*row(2*order+k)*oscutil.osc_component_spectrum(row(k), ...
                2*pi*row(order+k)/fs,Hk(:,2*k-1:2*k),omega);
        end
        nll = 0;
        for m=1:numel(bins)
            Sm = S(:,:,m);
            assert(norm(Sm-Sm','fro')<=1e-12*norm(Sm,'fro'));
            R = chol((Sm+Sm')/2);
            z = R'\Z(:,bins(m));
            nll = nll+2*sum(log(diag(R)))+real(z'*z);
        end
        assert(abs(osc_AIC(order)-2*(nll+numel(row)))<1e-6*abs(osc_AIC(order)));
    end
    fprintf('PASS: 20-channel EEG, all %d in-band AIC scores, selected K=%d and both figures.\n',MAX_OSC,K);
end

function restore_figures(visibility,original)
    close(setdiff(findall(groot,'Type','figure'),original));
    set(groot,'defaultFigureVisible',visibility);
end
