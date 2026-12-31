function H = osc_observation_matrix(c,J,K)
% Column k of c holds the loading pairs for variables 2 through J.
    H = zeros(J,2*K);
    H(1,1:2:end) = 1;
    if J==1 && isempty(c), return; end
    assert(isequal(size(c),[2*(J-1) K]),'osc_decomp:LoadingSize', ...
        'Expected c to be a 2*(J-1) by K matrix with one column per oscillator.');
    H(2:end,1:2:end) = c(1:2:end,:);
    H(2:end,2:2:end) = c(2:2:end,:);
end
