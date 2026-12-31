function rows = benchmark_whittle_kernel
% Fixed-parameter timings only. No solver, smoothing or data import is timed.
% Columns: channels, K, bins, scaled NLL and score errors, old/new ms, ratio.
    folder = fileparts(mfilename('fullpath'));
    root = fileparts(folder);
    previous = pwd;
    old_path = path;
    cleanup = onCleanup(@() restore(previous,old_path)); %#ok<NASGU>
    addpath(root,folder);
    if exist('OCTAVE_VERSION','builtin')
        addpath(fullfile(root,'private'));
    else
        cd(fullfile(root,'private'));
    end
    E = load(fullfile(root,'examples','data','EEGExampleData_20ch_10s.mat'));
    S = load(fullfile(root,'examples','data','NorthSouthSunspotData.mat'));
    inputs = {double(E.eeg(strcmp(E.channel_labels,'Oz'),:)),log1p(double(S.dat)), ...
              double(E.eeg(1:3,:)),double(E.eeg)};
    rows = zeros(4,8);
    for i=1:4
        Y = inputs{i}-mean(inputs{i},2);
        T = size(Y,2);
        if i==2
            bins = 1:floor(T/2)+1;
        else
            bins = 11:401;
        end
        K = 5;
        [x,ctx] = osc_initialize_from_spectrum(Y*(sqrt(numel(Y))/norm(Y,'fro')),K,oscutil.osc_fit_bounds(),bins);
        ctx.weights = ctx.weights*(T/sum(ctx.weights));
        old = @() whittle_v200_reference(x,ctx);
        current = @() osc_whittle_objective(x,ctx);
        [a,g] = old();
        [b,h] = current();
        err = [abs(a-b)/max(1,abs(a)) norm(g-h,inf)/max(1,norm(g,inf))];
        assert(all(err<1e-7));
        t = [measure(old) measure(current)];
        rows(i,:) = [size(Y,1),K,numel(bins),err,t,t(1)/t(2)];
        fprintf('J=%d, K=%d, M=%d, errors %.4g %.4g, QR %.5g ms, candidate %.5g ms, ratio %.4g\n',rows(i,:));
    end
end
function ms = measure(fun)
    timer = tic;
    [~,~] = fun();
    n = max(1,min(5000,ceil(0.08/max(toc(timer),eps))));
    times = zeros(1,5);
    for j=1:5
        timer = tic;
        for k=1:n
            [a,g] = fun();
        end
        times(j) = 1000*toc(timer)/n;
    end
    assert(isfinite(a) && all(isfinite(g)));
    ms = median(times);
end
function restore(folder,p)
    cd(folder);
    path(p);
end
