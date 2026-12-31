function [objective,bins,ss_interval,orders,solver,grow,score_whittle] = osc_parse_fit_options(T,fs,kalman_cutoff,args)
% Parse the likelihood, frequency range, Fourier-bin stride, model orders and solver.
% Input:
%    T:             Number of samples
%    fs:            Sampling frequency
%    kalman_cutoff: Records shorter than this use Kalman when no likelihood is given
%    args:          Arguments of osc_decomp after fs (cell)
% Output:
%    objective:     'whittle' or 'kalman'
%    bins:          One-based Fourier indices in the frequency range
%    ss_interval:   Fourier-bin stride (integer)
%    orders:        Numbers of oscillators to fit
%    solver:        'fmincon' or 'fminunc'
%    grow:          Optional multichannel Whittle proposal (logical)
%    score_whittle: Score the selected Fourier bins instead of the full record
    validateattributes(fs,{'numeric'},{'real','scalar','finite','positive'},'osc_decomp','fs');
    grow = false;
    option_names = {'FixedOrder','Solver','Grow'};
    is_named_option = @(v) (ischar(v) || isStringScalar(v)) && any(strcmpi(v,option_names));
    MAX_OSC = 5;
    if ~isempty(args) && ~is_named_option(args{1})
        MAX_OSC = args{1};
        args = args(2:end);
    end
    validateattributes(MAX_OSC,{'numeric'},{'real','scalar','finite','integer','positive'},'osc_decomp','MAX_OSC');
    fixed_order = false;
    solver = 'fmincon';
    first_option = find(cellfun(is_named_option,args),1);
    if ~isempty(first_option)
        options = inputParser;
        options.FunctionName = 'osc_decomp';
        options.PartialMatching = false;
        addParameter(options,'FixedOrder',false,@(v) islogical(v) && isscalar(v));
        addParameter(options,'Solver',solver);
        addParameter(options,'Grow',false,@(v) islogical(v) && isscalar(v));
        parse(options,args{first_option:end});
        fixed_order = options.Results.FixedOrder;
        solver = options.Results.Solver;
        grow = options.Results.Grow;
        mustBeTextScalar(solver);
        solver = lower(char(solver));
        if ~ismember(solver,{'fmincon','fminunc'})
            error('osc_decomp:Solver','Expected Solver to be ''fmincon'' or ''fminunc''.');
        end
        args = args(1:first_option-1);
    end
    objective = 'whittle';
    if T < kalman_cutoff
        objective = 'kalman';
    end
    if ~isempty(args)
        mustBeTextScalar(args{1});
        objective = lower(char(args{1}));
        if ~ismember(objective,{'kalman','whittle'})
            error('osc_decomp:Objective','Unknown likelihood "%s". Expected whittle or kalman.',objective);
        end
        args = args(2:end);
    end
    if numel(args)>2
        error('osc_decomp:TooManyOptions','After the objective, supply only the frequency range and optional Fourier-bin stride.');
    end
    optional = {[],[]};
    optional(1:numel(args)) = args;
    [bins,restricted,ss_interval] = oscutil.osc_frequency_bins(T,fs,optional{1},optional{2},objective);
    % A restricted range can include every bin when the record length is odd.
    score_whittle = restricted || ss_interval>1;
    if numel(bins) < MAX_OSC
        error('osc_decomp:TooManyOscillators', ...
            'MAX_OSC=%d exceeds the %d Fourier bins in the frequency range.',MAX_OSC,numel(bins));
    end
    if fixed_order
        orders = MAX_OSC;
    else
        orders = 1:MAX_OSC;
    end
end
