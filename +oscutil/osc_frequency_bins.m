function [bins, restricted, ss_interval] = osc_frequency_bins(T, fs, frequency_range, ss_interval, objective)
% One-based one-sided Fourier indices shared by fitting and likelihood derivatives.
% Input:
%    T:               Number of samples
%    fs:              Sampling frequency
%    frequency_range: [lower upper] in the units of fs, or [] for [0 fs/2].
%                     A scalar in this position specifies the Fourier-bin stride.
%    ss_interval:     Fourier-bin stride (integer), or [] for 1
%    objective:       'whittle' or 'kalman'; Kalman allows neither a restricted
%                     range nor a stride above 1
% Output:
%    bins:            One-based indices of the one-sided Fourier bins in the range
%    restricted:      true if the range is narrower than [0 fs/2]
%    ss_interval:     The Fourier-bin stride
    if (isnumeric(frequency_range) || islogical(frequency_range)) && isscalar(frequency_range)
        tmp = frequency_range;
        frequency_range = ss_interval;
        ss_interval = tmp;
    elseif isequal(ss_interval, [])
        ss_interval = 1;
    end
    validateattributes(ss_interval, {'numeric','logical'}, {'real','scalar','finite','integer','positive'}, ...
        'osc_decomp', 'ss_interval');
    if ss_interval > 1 && ~strcmpi(objective,'whittle')
        error('osc_decomp:StrideObjective','A Fourier-bin stride requires the Whittle objective.');
    end
    bins = 1:(floor(T/2)+1);
    restricted = false;
    if isequal(frequency_range, [])
        return
    end
    validateattributes(fs, {'numeric'}, {'real','scalar','finite','positive'});
    fs = double(fs);
    validateattributes(frequency_range, {'numeric'}, {'real','vector','numel',2,'finite'});
    limits = double(frequency_range(:)');
    if limits(1) < 0 || limits(2) > fs/2 || limits(1) >= limits(2)
        error('osc_decomp:FrequencyRange','Require 0 <= lower < upper <= fs/2 (Hz).');
    end
    restricted = ~isequal(limits, [0 double(fs)/2]);
    if restricted && ~strcmpi(objective,'whittle')
        error('osc_decomp:FrequencyObjective','A restricted frequency range requires the Whittle objective.');
    end
    hz = (bins-1) * (double(fs)/T);
    % Account for roundoff when an endpoint is specified as k*fs/T.
    bins = bins(hz >= limits(1)-4*eps(limits(1)) & hz <= limits(2)+4*eps(limits(2)));
    if isempty(bins)
        error('osc_decomp:EmptyFrequencyRange','The frequency range contains no Fourier bin.');
    end
end
