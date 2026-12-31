function conf = angle_conf_MC(state_mean,state_cov,prob,seeds)
    n_mc = size(seeds,2);
    phi = atan2(state_mean(2),state_mean(1));
    P = [cos(phi) sin(phi); -sin(phi) cos(phi)];
    cov_sqrt = sqrtm(state_cov);
    seeds = norm(state_mean)*[ones(1,n_mc); zeros(1,n_mc)] + P*cov_sqrt*seeds;

    phases = atan2(seeds(2,:), seeds(1,:));

    [~, I] = sort(abs(phases));
    selected_phases = phases(I(1:ceil(prob*n_mc)));

    conf = [phi + min(selected_phases), phi + max(selected_phases)];

    conf = atan2(sin(conf),cos(conf));
    if conf(1) > conf(2)
        conf(2) = conf(2) + 2*pi;
    end
end
