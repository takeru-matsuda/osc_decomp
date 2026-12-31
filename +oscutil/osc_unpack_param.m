function [a,f,sigma2,c,tau2] = osc_unpack_param(param,J)
% Read one fitted model in the coordinate order used by both Hessians.
    if ~isstruct(param) || ~isscalar(param) || ...
            ~all(isfield(param,{'a','f','sigma2','c','tau2'}))
        error('osc_decomp:ParameterType', ...
            'Pass one fitted model, e.g. param(K), with fields a, f, sigma2, c and tau2.');
    end
    K = numel(param.a);
    c = param.c;
    if J==1 && isnumeric(c) && isequal(size(c),[0 0])
        c = zeros(0,K);
    end
    if K==0 || numel(param.f)~=K || numel(param.sigma2)~=K || ~isscalar(param.tau2)
        error('osc_decomp:ParameterSize','Parameter sizes must match the model and the number of rows in Y.');
    end
    if ~isequal(size(c),[2*(J-1) K])
        error('osc_decomp:ParameterSize', ...
            'Expected param.c to be a %d by %d matrix with one column per oscillator.',2*(J-1),K);
    end
    if ~isnumeric(c) || ~isreal(c) || any(~isfinite(c(:)))
        error('osc_decomp:ParameterValue','Expected finite real loading coefficients in param.c.');
    end
    for value = {param.a,param.f,param.sigma2,param.tau2}
        v = value{1};
        if ~isnumeric(v) || ~isreal(v) || (~isempty(v) && ~isvector(v)) || any(~isfinite(v(:)))
            error('osc_decomp:ParameterValue','Expected finite real parameter vectors.');
        end
    end
    a = double(param.a(:).');
    f = double(param.f(:).');
    sigma2 = double(param.sigma2(:).');
    c = double(c);
    tau2 = double(param.tau2);
end
