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
    assert(K_max==10);
    check_param(param,J,1:K_max);
    assert(numel(AIC)==K_max && all(isfinite(AIC)));
    [expected_AIC,expected_K] = min(AIC);
    assert(K==expected_K && AIC_min==expected_AIC);
    assert(isequal(a,param(K).a) && isequal(f,param(K).f) && isequal(sigma2,param(K).sigma2));
    assert(tau2==param(K).tau2 && isequal(c,param(K).c));
    assert(isequal(size(c),[2*(J-1) K]));
    assert(isequal(H,oscutil.osc_observation_matrix(c,J,K)));
    for k=1:K
        assert(isequal(H(2:end,2*k-1:2*k),reshape(c(:,k),2,J-1).'));
    end
    assert(fit_seconds>0 && demo_seconds>=fit_seconds);
    assert(isequal(size(component_rms),[20 K]) && all(isfinite(component_rms(:))));
    assert(all(band_fraction>0 & band_fraction<=1));
    % Independently integrate each PSD in Hz for the reference electrode.
    for k=1:K
        power = @(v) sigma2(k)/fs*(1./((1-a(k))^2+4*a(k)*sin(pi*(v-f(k))/fs).^2) ...
            +1./((1-a(k))^2+4*a(k)*sin(pi*(v+f(k))/fs).^2));
        peak = f(k);
        split = peak(peak>frequency_range(1) & peak<frequency_range(2));
        ref = integral(power,frequency_range(1),frequency_range(2),'Waypoints',split);
        assert(abs(component_rms(1,k)^2-ref)<1e-6*max(1,ref));
    end
    check_state(state,T,1:K_max);
    assert(numel(setdiff(findall(groot,'Type','figure'),original))==2);
    assert(isequal(size(data.eeg),[20 1600]) && fs==160);
    assert(isequal(data.metadata.range_seconds_half_open,[0 10]));
    assert(isequal(Y,data.eeg-mean(data.eeg,2)));

    % Reconstruct the spatial spectra of every candidate and verify its in-band AIC.
    bins = oscutil.osc_frequency_bins(T,fs,frequency_range,1,'whittle');
    assert(isequal(frequency_range,[1 40]) && numel(bins)==391);
    omega = 2*pi*(bins-1)/T;
    Z = fft(Y,[],2)/sqrt(T);
    for order=1:K_max
        p = param(order);
        Hk = oscutil.osc_observation_matrix(p.c,J,order);
        S = repmat(p.tau2*eye(J),1,1,numel(bins));
        for k=1:order
            S = S+2*pi*p.sigma2(k)*oscutil.osc_component_spectrum(p.a(k), ...
                2*pi*p.f(k)/fs,Hk(:,2*k-1:2*k),omega);
        end
        nll = 0;
        for m=1:numel(bins)
            Sm = S(:,:,m);
            assert(norm(Sm-Sm','fro')<=1e-12*norm(Sm,'fro'));
            R = chol((Sm+Sm')/2);
            z = R'\Z(:,bins(m));
            nll = nll+2*sum(log(diag(R)))+real(z'*z);
        end
        assert(abs(AIC(order)-2*(nll+(2*J+1)*order+1))<1e-6*abs(AIC(order)));
    end
    fprintf('PASS: 20-channel EEG, all %d in-band AIC scores, selected K=%d and both figures.\n',K_max,K);
end

function restore_figures(visibility,original)
    close(setdiff(findall(groot,'Type','figure'),original));
    set(groot,'defaultFigureVisible',visibility);
end
