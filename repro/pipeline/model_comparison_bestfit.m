function [results_V, results_VTU, results_VRU, results_VTURU] = model_comparison_bestfit(data)
% MODEL_COMPARISON_BESTFIT  Same 4 models and options as model_comparison.m @9b783af (the version
% that wrote the canonical results_glme_fig3_nozscore.mat), but each model is fitted with several
% optimizer settings and the maximum-likelihood solution is kept.
% Why: in R2024b the default quasi-Newton start converges to a poor optimum for the models with
% V/TU (BIC 11998 vs 8315). 'Optimizer','fminunc' or 'StartMethod','random' reach the cached
% optimum (see README "Known discrepancies"). Picking the max-likelihood fit is not a change of
% model, only of numerical optimisation.
    tbl = data2table(data,0,1); % don't standardize, exclude timeouts
    base = {'Distribution','Binomial','Link','Probit','FitMethod','Laplace', 'CovariancePattern','diagonal'};
    variants = {{}, {'Optimizer','fminunc'}, {'StartMethod','random'}};
    f = {'C ~ -1 + V + (-1 + V|S)', 'C ~ -1 + VTU + (-1 + VTU|S)', ...
         'C ~ -1 + V + RU + (-1 + V + RU|S)', 'C ~ -1 + V + RU + VTU + (-1 + V + RU + VTU|S)'};
    res = cell(1, 4);
    for i = 1:4
        best = []; bestv = '';
        for j = 1:numel(variants)
            rng(0);   % StartMethod 'random' draws from the global stream
            try
                r = fitglme(tbl, f{i}, base{:}, variants{j}{:});
            catch err
                fprintf('  %s | %s failed: %s\n', f{i}, strjoin(cellfun(@num2str, variants{j}, 'UniformOutput', false), ' '), err.message);
                continue
            end
            fprintf('  %s | %-24s | LL %.3f  BIC %.2f\n', f{i}, strjoin(cellfun(@num2str, variants{j}, 'UniformOutput', false), ' '), r.LogLikelihood, r.ModelCriterion.BIC);
            if isempty(best) || r.LogLikelihood > best.LogLikelihood + 1e-6
                best = r; bestv = strjoin(cellfun(@num2str, variants{j}, 'UniformOutput', false), ' ');
            end
        end
        fprintf('  -> kept: %s\n', bestv);
        res{i} = best;
    end
    [results_V, results_VTU, results_VRU, results_VTURU] = res{:};
    save results_glme_fig3_nozscore_refit_bestfit results_V results_VTU results_VRU results_VTURU
end
