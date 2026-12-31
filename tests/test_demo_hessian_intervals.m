function test_demo_hessian_intervals(name)
% Run one named example or all three. Requires Optimization Toolbox.
    names = {'eeg_Oz','lynx','sunspot'};
    if nargin>0
        names = {validatestring(name,names)};
    end
    visibility = get(groot,'defaultFigureVisible');
    original = findall(groot,'Type','figure');
    state = rng;
    original_folder = pwd;
    original_path = path;
    cleanup = onCleanup(@() restore_state(visibility,original,state,original_folder,original_path));
    set(groot,'defaultFigureVisible','off');
    root = fileparts(fileparts(mfilename('fullpath')));
    cd(root);
    for j=1:numel(names)
        % Exercise the documented launch before the package root is on the path.
        if any(strcmp(strsplit(path,pathsep),root))
            rmpath(root);
        end
        check_demo(names{j});
        if strcmp(names{j},'lynx')
            assert(numel(setdiff(findall(groot,'Type','figure'),original))==3);
        end
        cd(fullfile(root,'examples'));
        assert(strcmp(which('osc_decomp'),fullfile(root,'osc_decomp.m')));
        cd(root);
        close(setdiff(findall(groot,'Type','figure'),original));
    end
end

function check_demo(name)
    if any(strcmp(name,{'lynx','eeg_Oz'}))
        previous = warning('error','osc_decomp:Optimality');
        restore_warning = onCleanup(@() warning(previous));
    end
    run(fullfile('examples',['demo_' name '.m']));
    assert(isequal(size(freq_ci),[K 2]) && all(isfinite(freq_ci(:))));
    assert(all(freq_ci(:,1)<=osc_f(:) & osc_f(:)<=freq_ci(:,2)));
    assert(all(freq_ci(:,1)>=0 & freq_ci(:,2)<=fs/2));
    assert(ci.fixed_noise==any(strcmp(name,{'eeg_Oz','lynx'})));
    assert(contains(ci.note,'conditional')==ci.fixed_noise);
    if strcmp(name,'eeg_Oz')
        assert(MAX_OSC==10 && numel(y)==1600 && fs==160);
        reference = data.eeg(strcmp(data.channel_labels,'Oz'),:);
        assert(isequal(y,reference-mean(reference)));
        assert(numel(osc_AIC)==MAX_OSC && all(isfinite(osc_AIC)));
        [~,best] = min(osc_AIC);
        assert(K==best && isequal(param,osc_param(best,1:3*best+1)));
        assert(isequal(osc_f,osc_param(best,best+(1:best))));
        assert(fit_seconds>0 && ci_seconds>0 && demo_seconds>=fit_seconds+ci_seconds);
        assert(isequal(frequency_range,[1 40]) && isequal(xlim,frequency_range));
        assert(K==5);
        alpha = find(osc_f>=8 & osc_f<=13);
        assert(isscalar(alpha) && max(abs(freq_ci(alpha,:)-[10.46 10.76]))<0.02);
    else
        assert(isequal(period_ci,1./freq_ci(:,[2 1])));
        assert(all(period_ci(:,1)<1./osc_f(:) & 1./osc_f(:)<period_ci(:,2)));
    end
    if strcmp(name,'sunspot')
        % Check the selected order against independently computed Gaussian
        % scores. Different Whittle optima can change the winning order.
        check_gaussian_aic(Y,fs,osc_param,osc_AIC);
        [~,best] = min(osc_AIC);
        assert(K==best && isequal(osc_f,osc_param(K,K+(1:K))));
        for panels=[component_axes(:),phase_axes(:)]
            assert(strcmp(panels(end).XLabel.String,'Time (years)'));
            for k=1:K
                assert(strcmp(panels(k).YLabel.String,sprintf('%.2f yr',1/osc_f(k))));
            end
        end
        for j=1:2
            ax = spectrum_axes(j);
            assert(contains(ax.Title.String,hemispheres(j)) && strcmp(ax.XLabel.String,'Frequency (cycles/year)'));
            peak = findobj(ax,'Type','line','Marker','o');
            assert(~isempty(findobj(ax,'Type','text','String',sprintf('%.2f years',1/peak.XData))));
        end
        assert(all(isfinite(phase_diff)) && all(isfinite(time_lag)));
        assert(all(phase_ci(:,1)<phase_diff & phase_diff<phase_ci(:,2)));
        assert(max(abs(time_lag-phase_diff./(2*pi*osc_f(:))))<1e-12);
        unresolved = freq_ci(:,1)==0 | (phase_ci(:,1)==0 & phase_ci(:,2)==2*pi);
        assert(isequal(isinf(period_ci(:,2)),freq_ci(:,1)==0));
        assert(isequal(all(isnan(lag_ci),2),unresolved));
        finite_rows = all(isfinite(lag_ci),2);
        assert(isequal(finite_rows,~unresolved));
        assert(all(lag_ci(finite_rows,1)<time_lag(finite_rows) & time_lag(finite_rows)<lag_ci(finite_rows,2)));
        assert(phase_ci(1,1)>0 && lag_ci(1,1)>0);
        fprintf('PASS: sunspot phase and time-lag confidence intervals.\n');
    end
    fprintf('PASS: demo_%s Hessian confidence intervals (K=%d).\n',name,K);
end

function restore_state(visibility,original,state,original_folder,original_path)
    close(setdiff(findall(groot,'Type','figure'),original));
    set(groot,'defaultFigureVisible',visibility);
    rng(state);
    cd(original_folder);
    path(original_path);
end
