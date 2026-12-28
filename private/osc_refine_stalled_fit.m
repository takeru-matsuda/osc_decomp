function [x,value,stationary] = osc_refine_stalled_fit(objective,x,lower,upper,scale,tolerance)
% Refine a stalled box-constrained fit using its analytic gradient.
% Input:
%    objective:     Handle returning [value,gradient]
%    x:             Starting point
%    lower, upper:  Bounds
%    scale:         Coordinate scales (frequencies scaled by their peak widths)
%    tolerance:     Optimality tolerance on the projected, scaled gradient
% Output:
%    x:             Last point reached
%    value:         Objective at x
%    stationary:    true if the projected, scaled gradient is within tolerance
%
% Use the frequency scaling of the SQP refinement. At a bound, only a
% gradient pointing towards a feasible descent step counts against convergence.
    x = max(lower,min(upper,x));
    stationary = false;
    max_updates = min(40,2*numel(x));
    for update=0:max_updates
        [value,gradient] = objective(x);
        if ~isfinite(value) || any(~isfinite(gradient))
            return;
        end
        descent = max((lower-x)./scale,min((upper-x)./scale,-gradient.*scale));
        [residual,j] = max(abs(descent));
        stationary = residual<=tolerance;
        if stationary || update==max_updates
            return;
        end

        % Find a zero of the largest remaining downhill derivative, or move to
        % its bound. Bracketing derivatives avoids subtracting nearly equal NLLs.
        direction = sign(descent(j));
        if direction>0
            available = upper(j)-x(j);
        else
            available = x(j)-lower(j);
        end
        limit = min(scale(j),available);
        h = min(limit,sqrt(eps)*max(1,abs(x(j))));
        slope = directional_derivative(h);
        while slope<0 && h<limit
            h = min(4*h,limit);
            slope = directional_derivative(h);
        end
        if ~isfinite(slope)
            return;
        end
        if slope>0
            h = fzero(@directional_derivative,[0 h]);
        end
        trial = x;
        trial(j) = max(lower(j),min(upper(j),x(j)+direction*h));
        if trial(j)==x(j)
            return;
        end
        trial_value = objective(trial);
        if ~isfinite(trial_value) || trial_value>value+32*eps(max(1,abs(value)))
            return;
        end
        x = trial;
    end

    function slope = directional_derivative(distance)
        candidate = x;
        candidate(j) = max(lower(j),min(upper(j),x(j)+direction*distance));
        [~,g] = objective(candidate);
        slope = direction*g(j);
    end
end
