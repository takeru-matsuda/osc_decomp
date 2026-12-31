function print_aic_table(AIC)
% Display the scores for K = 1,...,numel(AIC) relative to the minimum.
    AIC = AIC(:);
    disp(table((1:numel(AIC))',AIC,AIC-min(AIC), ...
        'VariableNames',{'K','AIC','Delta_AIC'}));
end
