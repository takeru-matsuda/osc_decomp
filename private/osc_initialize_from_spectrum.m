function [x,ctx,lb,ub,info] = osc_initialize_from_spectrum(Y,K,opts,bins_fit)
% Initialize frequencies, damping and loadings from multitaper spectra and set optimizer bounds.
% Input:
%    Y:             Data divided by its RMS (J x T)
%    K:             Number of oscillators (integer)
%    opts:          Bounds from oscutil.osc_fit_bounds
%    bins_fit:      One-based Fourier indices in the frequency range
% Output:
%    x:             Initial optimizer vector (see osc_decode_fit_parameters)
%    ctx:           Fitting context: J, K, T, omega, Z, weights, map, free, anchors
%    lb, ub:        Bounds of the optimizer vector
%    info:          Seed frequencies, seed noise level, preconditioner and anchors
%
% Steps: (1) Fourier coefficients and endpoint weights of the fitted bins,
% (2) a preconditioner from the data singular values, (3) a multitaper
% cross-spectrum, (4) K well-separated spectral peaks as seed frequencies,
% (5) damping from each peak's half-power width and loadings from its
% leading cross-spectral eigenvector, (6) an initial noise level, and
% (7) a rotation anchor per loading pair.
    [J,T] = size(Y);
    M = numel(bins_fit);

    % (1) One-sided Fourier coefficients. DC and an even-length Nyquist bin have half weight.
    ctx.J = J;
    ctx.K = K;
    ctx.T = T;
    ctx.omega = 2*pi*(bins_fit-1)/T;
    Z = fft(Y,[],2)/sqrt(T);
    ctx.Z = Z(:,bins_fit);
    ctx.weights = ones(1,M);
    ctx.weights(bins_fit==1 | (rem(T,2)==0 & bins_fit==T/2+1)) = 0.5;

    % (2) This is an invertible parameter preconditioner, not data truncation.
    [U,S,~] = svd(Y/sqrt(T),'econ');
    sd = diag(S);
    if numel(sd) < J
        error('osc_decomp:Length','Y needs at least as many samples as channels.');
    end
    sd = max(sd,opts.PreconditionFloor);
    ctx.map = U*diag(sd);

    % (3) Multitaper cross-spectral matrices with sine tapers.
    n_tapers = min(5,max(1,floor(T/20)));
    spec = complex(zeros(J,J,M));
    t = 1:T;
    for j=1:n_tapers
        taper = sqrt(2/(T+1))*sin(pi*j*t/(T+1));
        z = fft(Y.*taper,[],2);
        z = z(:,bins_fit);
        for m=1:M
            spec(:,:,m) = spec(:,:,m) + z(:,m)*z(:,m)'/n_tapers;
        end
    end
    band_power = zeros(1,M);
    for m=1:M
        band_power(m) = real(trace(spec(:,:,m)));
    end

    % (4) Seed frequencies: local maxima at least 3 bins apart, strongest first,
    % then the strongest remaining bins if there are fewer than K peaks.
    candidates = find(band_power(2:end-1) >= band_power(1:end-2) & band_power(2:end-1) > band_power(3:end)) + 1;
    [~,ord] = sort(band_power(candidates),'descend');
    candidates = candidates(ord);
    bins = [];
    for b=candidates
        if isempty(bins) || all(abs(b-bins) >= 3)
            bins(end+1) = b; %#ok<AGROW>
        end
        if numel(bins) == K
            break
        end
    end
    if numel(bins) < K
        [~,ord] = sort(band_power,'descend');
        for b=ord
            if ~ismember(b,bins)
                bins(end+1) = b; %#ok<AGROW>
            end
            if numel(bins) == K
                break
            end
        end
    end
    if numel(bins) < K
        error('osc_decomp:InsufficientSeeds','There are fewer in-band Fourier bins than requested oscillators.');
    end

    % (5) Loadings from the leading eigenvector of each peak's cross-spectrum,
    % scaled to share the data power equally. The half-power half-width of a
    % peak approximates the decay rate.
    bins = sort(bins);
    B = zeros(J,2*K);
    theta = ctx.omega(bins)';
    decay = zeros(K,1);
    for k=1:K
        b = bins(k);
        A = (spec(:,:,b) + spec(:,:,b)')/2;
        [V,D] = eig(A,'vector');
        [~,idx] = max(real(D));
        v = V(:,idx);
        B(:,2*k-1:2*k) = sqrt(sum(Y(:).^2)/T/K)*[real(v), -imag(v)];
        l = b;
        r = b;
        while l > 1 && band_power(l) > band_power(b)/2
            l = l - 1;
        end
        while r < M-1 && band_power(r) > band_power(b)/2
            r = r + 1;
        end
        decay(k) = max(0.005,min(0.3,pi*(r-l)/T));
    end

    % (6) Use the residual outside the loading span only for an initial noise
    % estimate, never to restrict the fit.
    [V,D,~] = svd(B,'econ');
    d = diag(D);
    rr = sum(d > max(d)*1e-5);
    if rr < J
        E = Y - V(:,1:rr)*(V(:,1:rr)'*Y);
        tau = sqrt(sum(E(:).^2)/T/(J-rr));
    else
        tau = 0.1;
    end
    tau = max(10*opts.NoiseFloor,min(1,tau));

    % (7) In preconditioned coordinates, rotate each loading pair so that its
    % largest row has a zero second coordinate, and fix that coordinate.
    C = diag(1./sd)*U'*B;
    free = true(size(C));
    anchors = zeros(K,1);
    for k=1:K
        j = 2*k-1:2*k;
        [~,anchor] = max(sum(C(:,j).^2,2));
        anchors(k) = anchor;
        row = C(anchor,j);
        ang = atan2(row(2),row(1));
        rot = [cos(ang), -sin(ang); sin(ang), cos(ang)];
        C(:,j) = C(:,j)*rot;
        C(anchor,j(2)) = 0;
        free(anchor,j(2)) = false;
    end
    ctx.free = free;
    ctx.anchors = anchors;

    loadings = C(free);
    x = [log(decay); theta; log(tau); loadings(:)];
    lb = [repmat(log(opts.MinDecay),K,1); repmat(opts.MinFrequency,K,1); log(opts.NoiseFloor); -inf(nnz(free),1)];
    ub = [repmat(log(opts.MaxDecay),K,1); repmat(pi-opts.MinFrequency,K,1); log(opts.MaxNoise); inf(nnz(free),1)];
    x = max(lb,min(ub,x));
    info.seed_frequency = theta/(2*pi);
    info.seed_noise_sd = tau;
    info.precondition_sd = sd;
    info.anchor_coordinates = anchors;
end
