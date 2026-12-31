function best_x = osc_optimize_parameters(target,x0,lb,ub,K,T,solver,is_whittle,num_starts)
% Refine the best of the three ordinary starts, or one screened start.
% Input:
%    target:        Objective handle returning [value,gradient] in optimizer coordinates
%    x0:            Initial optimizer vector (see osc_decode_fit_parameters)
%    lb, ub:        Bounds of the optimizer vector
%    K:             Number of oscillators
%    T:             Number of samples; sets the frequency offsets of the extra starts
%    solver:        'fmincon' or 'fminunc'
%    is_whittle:    true when target is the Whittle objective
%    num_starts:    Three ordinary starts by default, one for a screened proposal
% Output:
%    best_x:        Best optimizer vector found
%
% Warns with osc_decomp:Optimality when the best fit still misses the solver's
% optimality criterion.
    if nargin<9, num_starts = 3; end
    use_fminunc = strcmp(solver,'fminunc');
    common = {'Display','off','SpecifyObjectiveGradient',true,'MaxIterations',250, ...
        'MaxFunctionEvaluations',50000,'OptimalityTolerance',1e-6,'StepTolerance',1e-11};
    if use_fminunc
        options = optimoptions('fminunc','Algorithm','quasi-newton',common{:},'FunctionTolerance',1e-12);
        bounded = isfinite(lb) & isfinite(ub);
        lower = lb(bounded);
        width = ub(bounded)-lower;
        objective = @(z) transformed_objective(z,target,bounded,lower,width);
    else
        options = optimoptions('fmincon','Algorithm','interior-point',common{:}, ...
            'HessianApproximation','lbfgs','ConstraintTolerance',1e-10);
    end

    best = Inf;
    for start=1:num_starts
        x = x0;
        if start>1
            x(1:K) = x(1:K)+(-1)^start*0.6;
            x(K+1:2*K) = x(K+1:2*K)+(-1)^start*(start-1)*pi/T;
            x(2*K+1) = x(2*K+1)+0.3*(start-1);
        end
        x = max(lb,min(ub,x));
        if use_fminunc
            % Move boundary starts just inside the box before taking the logit.
            fraction = (x(bounded)-lower)./width;
            fraction = max(1e-10,min(1-1e-10,fraction));
            z = x;
            z(bounded) = log(fraction)-log1p(-fraction);
            [point,value,flag] = fminunc(objective,z,options);
        else
            [point,value,flag] = fmincon(target,x,[],[],[],[],lb,ub,[],options);
        end
        if isfinite(value) && value<best
            best = value;
            best_point = point;
            best_flag = flag;
        end
    end
    if ~isfinite(best)
        error('osc_decomp:Fit','No finite fit for K=%d.',K);
    end

    if best_flag~=1 && (use_fminunc || is_whittle || best_flag==0)
        max_iterations = max(600,8*numel(x0));
        max_evaluations = max(10000,16*max_iterations);
        if use_fminunc
            refine = optimoptions(options,'MaxIterations',max_iterations,'MaxFunctionEvaluations',max_evaluations);
            [point,value,flag] = fminunc(objective,best_point,refine);
        else
            % Scale each frequency by its linewidth or the Fourier-bin spacing.
            origin = best_point;
            step = ones(size(origin));
            step(K+1:2*K) = max(exp(origin(1:K)),2*pi/T);
            refine = optimoptions(options,'Algorithm','sqp','HessianApproximation','bfgs', ...
                'MaxIterations',max_iterations,'MaxFunctionEvaluations',max_evaluations);
            verified_point = [];
            if is_whittle
                previous_value = Inf;
                tried_polish = false;
                refine = optimoptions(refine,'OutputFcn',@check_narrow_peak);
            end
            [delta,value,flag] = fmincon(@scaled_objective,zeros(size(origin)),[],[],[],[], ...
                (lb-origin)./step,(ub-origin)./step,[],refine);
            if ~isempty(verified_point)
                best_x = verified_point;
                return
            end
            point = origin+step.*delta;
        end
        if isfinite(value) && value<=best+32*eps(max(1,abs(best)))
            best = value;
            best_point = point;
            best_flag = flag;
        end
    end
    converged = best_flag==1;
    if ~use_fminunc && is_whittle && (best_flag==0 || best_flag==2)
        % Check the actual box-constrained optimum after a budget or step-size stop.
        step = ones(size(best_point));
        step(K+(1:K)) = max(exp(best_point(1:K)),2*pi/T);
        [point,value,stationary] = osc_refine_stalled_fit(target,best_point,lb,ub,step,options.OptimalityTolerance);
        if stationary && value<=best+32*eps(max(1,abs(best)))
            best_point = point;
            converged = true;
        end
    end
    if ~converged
        warning('osc_decomp:Optimality','K=%d returned a finite fit with %s exitflag %d.',K,solver,best_flag);
    end
    if use_fminunc
        best_x = bounded_parameters(best_point,bounded,lower,width);
    else
        best_x = best_point;
    end

    function [v,g] = scaled_objective(delta)
        if nargout>1
            [v,g] = target(origin+step.*delta);
            g = g.*step;
        else
            v = target(origin+step.*delta);
        end
    end

    function stop = check_narrow_peak(delta,progress,state)
        % A sub-bin peak can trade center frequency against loading with
        % almost constant likelihood. Probe once after progress levels off.
        stop = false;
        if tried_polish || ~strcmp(state,'iter') || mod(progress.iteration,numel(x0))~=0
            return
        end
        change = abs(previous_value-progress.fval);
        previous_value = progress.fval;
        candidate = origin+step.*delta;
        if change>sqrt(eps)*max(1,abs(progress.fval)) || all(exp(candidate(1:K))>=2*pi/T)
            return
        end
        tried_polish = true;
        [polished,nll,stationary] = osc_refine_stalled_fit(target,candidate,lb,ub,step,options.OptimalityTolerance);
        reference = min(best,progress.fval);
        if stationary && nll<=reference+32*eps(max(1,abs(reference)))
            verified_point = polished;
            stop = true;
        end
    end
end

function [value,gradient] = transformed_objective(z,target,bounded,lower,width)
    if nargout>1
        [x,derivative] = bounded_parameters(z,bounded,lower,width);
        [value,gradient] = target(x);
        gradient = gradient.*derivative;
    else
        value = target(bounded_parameters(z,bounded,lower,width));
    end
end

function [x,derivative] = bounded_parameters(z,bounded,lower,width)
% Logistic map on finite intervals. Loadings use their original coordinates.
    u = z(bounded);
    h = exp(-abs(u));
    fraction = 1./(1+h);
    negative = u<0;
    fraction(negative) = h(negative)./(1+h(negative));
    x = z;
    x(bounded) = lower+width.*fraction;
    if nargout>1
        derivative = ones(size(z));
        derivative(bounded) = width.*h./(1+h).^2;
    end
end
