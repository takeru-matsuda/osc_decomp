function [covariance,info] = osc_hessian_covariance(hessian)
% Invert a positive definite observed information matrix after diagonal scaling.
% Input:
%    hessian:       Observed information (Hessian of the negative log likelihood)
% Output:
%    covariance:    Its inverse, or [] when it is not positive definite or is singular
%    info:          Struct with fields valid, reason and reciprocal_condition
    covariance = [];
    info = struct('valid',false,'reason','','reciprocal_condition',0);
    if isempty(hessian) || ~isreal(hessian) || any(~isfinite(hessian),'all')
        info.reason = 'observed information is not finite and real';
        return
    end
    H = (hessian+hessian')/2;
    if any(diag(H)<=0)
        info.reason = 'observed information is not positive definite';
        return
    end
    % Frequencies, variances and loadings can have very different physical units.
    scale = sqrt(diag(H));
    H = (H./scale)./scale';
    [R,flag] = chol(H);
    info.reciprocal_condition = rcond(H);
    if flag~=0
        info.reason = 'observed information is not positive definite';
        return
    end
    if info.reciprocal_condition<1e-12
        info.reason = 'observed information is numerically singular';
        return
    end
    C = R\(R'\eye(size(H)));
    covariance = ((C+C')/2./scale)./scale';
    info.valid = true;
end
