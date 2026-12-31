function test_twin_stalled_fit
% Regression for the K=5 step-tolerance stop in the univariate twin demo.
    saved_rng = rng;
    old_path = path;
    previous_warning = warning('error','osc_decomp:Optimality');
    cleanup = onCleanup(@() restore(saved_rng,old_path,previous_warning));
    rng(121,'twister');
    root = fileparts(fileparts(mfilename('fullpath')));
    run(fullfile(root,'examples','twin_uni.m'));
    check_state(state,T,1:K_max);
    assert(numel(AIC)==5 && all(isfinite(AIC)));
    assert(AIC(K)==min(AIC) && all(isfinite(param(K).f)));
    fprintf('PASS: twin_uni with RNG seed 121 completed all five fits.\n');
end

function restore(saved_rng,old_path,previous_warning)
    rng(saved_rng);
    path(old_path);
    warning(previous_warning);
end
