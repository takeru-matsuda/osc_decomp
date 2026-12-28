function test_twin_stalled_fit
% Regression for the K=5 step-tolerance stop in the univariate twin demo.
    state = rng;
    old_path = path;
    previous_warning = warning('error','osc_decomp:Optimality');
    cleanup = onCleanup(@() restore(state,old_path,previous_warning));
    rng(121,'twister');
    root = fileparts(fileparts(mfilename('fullpath')));
    run(fullfile(root,'examples','twin_uni.m'));
    assert(numel(osc_AIC)==5 && all(isfinite(osc_AIC)));
    assert(osc_AIC(K)==min(osc_AIC) && all(isfinite(osc_f)));
    fprintf('PASS: twin_uni with RNG seed 121 completed all five fits.\n');
end

function restore(state,old_path,previous_warning)
    rng(state);
    path(old_path);
    warning(previous_warning);
end
