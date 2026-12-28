function label = format_confidence_interval(estimate,bounds,unit,number_format,reason)
% Include the point estimate even when the interval is unavailable.
    if nargin<4
        number_format = '%.2f';
    end
    if nargin<5
        reason = '';
    end
    if ~isfinite(estimate)
        label = 'undefined';
        return
    end
    label = [sprintf(number_format,estimate) ' ' unit];
    if all(~isnan(bounds))
        label = [label ' [' sprintf(number_format,bounds(1)) ', ' sprintf(number_format,bounds(2)) ']'];
    elseif isempty(reason)
        label = [label ' (CI unavailable)'];
    else
        label = [label ' (CI unavailable because ' reason ')'];
    end
end
