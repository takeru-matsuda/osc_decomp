function test_grow_sun
% Reconstruct the saved R 0.3.0 K=4 fit in normalized MATLAB coordinates.
% The numbers below are a regression fixture. No solver is called.
    folder = fileparts(mfilename('fullpath'));
    root = fileparts(folder);
    old = pwd;
    p = path;
    cleanup = onCleanup(@() restore(old,p)); %#ok<NASGU>
    addpath(root,folder);
    if exist('OCTAVE_VERSION','builtin')
        addpath(fullfile(root,'private'));
    else
        cd(fullfile(root,'private'));
    end
    D = load(fullfile(root,'examples','data','NorthSouthSunspotData.mat'));
    y = log1p(double(D.dat));
    y = y-mean(y,2);
    T = size(y,2);
    scale = norm(y,'fro')/sqrt(numel(y));
    a = [0.99320730242918387;0.85058624162081997;0.98937076543081393;0.97340204792471108];
    f = [0.086586100046675371;0.20637202284363595;1.6289555919776646;2.1176756452567824];
    sigma = [0.015922682763752978;0.0057396722719403794;8.0716599646757085e-05;0.0017847049843217543];
    H = [repmat([1 0],1,4);0.79257612126903609 0.34456492225196733 -2.24402030586509 ...
        -1.3702386114316625 2.4211926268273292 -0.14701182114701747 -0.083455563957056375 0.10505164511384925];
    [~,ctx,lb,ub] = osc_initialize_from_spectrum(y/scale,5,oscutil.osc_fit_bounds(),1:T/2+1);
    normalizer = sum(ctx.weights);
    ctx.weights = ctx.weights*(T/normalizer);
    base.decay = -log(a);
    base.theta = 2*pi*f/12;
    base.B = H.*kron(sqrt(sigma./(1-a.^2)).',[1 1])/scale;
    base.tau = sqrt(0.17574467357269738)/scale;
    base.value = (-107.76373702322732/2-21)/normalizer - 4*log(scale);
    [trial,alt] = osc_grow_seed(base,ctx,lb,ub,1,normalizer);
    assert(~isempty(trial) && abs(trial(10)*12/(2*pi)-2.87837837837838)<1e-9);
    [v,g] = osc_whittle_objective(trial,alt);
    [w,h] = whittle_v200_reference(trial,alt);
    assert(abs(v-w)<1e-9 && norm(g-h,inf)<1e-8*max(1,norm(h,inf)));
    gain = (base.value-v)*normalizer;
    assert(gain>5);
    base.value = v;
    assert(isempty(osc_grow_seed(base,ctx,lb,ub,1,normalizer)));
    ctx.Z(:) = 0;
    assert(isempty(osc_grow_seed(base,ctx,lb,ub,1,normalizer)));
    fprintf('PASS sun growth proposal %.8g cycles per year, log likelihood gain %.8g\n', ...
            trial(10)*12/(2*pi),gain);
end
function restore(folder,p)
    cd(folder);
    path(p);
end
