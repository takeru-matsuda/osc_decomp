function test_whittle_fast
% Compare the production objective with the archived v2.0.0 QR calculation.
    folder = fileparts(mfilename('fullpath'));
    root = fileparts(folder);
    state = rng;
    previous = pwd;
    old_path = path;
    cleanup = onCleanup(@() restore(previous,old_path,state)); %#ok<NASGU>
    addpath(root,folder);
    if exist('OCTAVE_VERSION','builtin')
        addpath(fullfile(root,'private'));
    else
        cd(fullfile(root,'private'));
    end
    rng(297);
    largest = [0 0];
    count = 0;
    for J=[1 2 3 20]
        for T=[63 64]
            for K=[1 3]
                Y = randn(J,T);
                [x,c] = osc_initialize_from_spectrum(Y,K,oscutil.osc_fit_bounds(),1:floor(T/2)+1);
                x(1:K) = log(linspace(.07,.16,K));
                x(K+(1:K)) = linspace(.38,1.97,K);
                for mode=1:3
                    ctx = c;
                    if mode==2
                        ctx.Z = c.Z(:,3:3:end-1);
                        ctx.weights = c.weights(3:3:end-1);
                        ctx.omega = c.omega(3:3:end-1);
                    end
                    ctx.weights = ctx.weights*T/sum(ctx.weights);
                    xt = x;
                    if mode==3
                        % Extreme near-bin peak, almost common-mode loadings.
                        xt(1) = log(1e-7);
                        xt(K+1) = ctx.omega(5);
                        xt(2*K+1) = log(1e-4);
                        if J>1
                            ctx.map(2:end,:) = repmat(ctx.map(1,:),J-1,1)+1e-6*ctx.map(2:end,:);
                        end
                    end
                    [v,g] = osc_whittle_objective(xt,ctx);
                    [ref,h] = whittle_v200_reference(xt,ctx);
                    err = [abs(v-ref)/max(1,abs(ref)) norm(g-h,inf)/max(1,norm(h,inf))];
                    largest = max(largest,err);
                    count = count+1;
                    assert(all(err<1e-7),'Mismatch for J=%d T=%d K=%d mode=%d: %.4g %.4g',J,T,K,mode,err);
                    assert(abs(osc_whittle_objective(xt,ctx)-v)<1e-11*max(1,abs(v)));
                    if mode<3
                        d = randn(size(xt));
                        d = d/norm(d);
                        step = 1e-6;
                        fd = (osc_whittle_objective(xt+step*d,ctx)-osc_whittle_objective(xt-step*d,ctx))/(2*step);
                        assert(abs(fd-g'*d)<2e-5*max(1,norm(g,inf)));
                    end
                end
            end
        end
    end
    % Force a block boundary and check accumulation against smaller chunks.
    for J=1:2
        [x,c] = osc_initialize_from_spectrum(randn(J,64),3,oscutil.osc_fit_bounds(),1:33);
        f = 401;
        c.weights = repmat(c.weights/f,1,f);
        c.omega = repmat(c.omega,1,f);
        c.Z = repmat(c.Z,1,f);
        [v,g] = osc_whittle_objective(x,c);
        c.omega = c.omega(1:33);
        c.weights = f*c.weights(1:33);
        c.Z = c.Z(:,1:33);
        [ref,h] = whittle_v200_reference(x,c);
        assert(abs(v-ref)<1e-9*max(1,abs(ref)) && norm(g-h,inf)<1e-9*max(1,norm(h,inf)));
    end
    fprintf('PASS %d QR comparisons, max scaled difference: value %.5g, gradient %.5g\n',count,largest);
end
function restore(folder,p,s)
    cd(folder);
    path(p);
    rng(s);
end
