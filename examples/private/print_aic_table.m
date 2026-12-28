function print_aic_table(aic)
% Display the scores for K = 1,...,numel(aic) relative to the minimum.
    aic = aic(:);
    disp(table((1:numel(aic))',aic,aic-min(aic), ...
        'VariableNames',{'K','AIC','Delta_AIC'}));
end
