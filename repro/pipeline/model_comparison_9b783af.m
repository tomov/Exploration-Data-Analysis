function [results_V, results_VTU, results_VRU, results_VTURU] = model_comparison_9b783af(data)
% MODEL_COMPARISON_9B783AF  model_comparison.m exactly as it was at commit 9b783af ("timeouts dealt
% with properly"), the version that wrote the canonical results_glme_fig3_nozscore.mat.
% Only difference from that commit: the output file name (so the cached file is never overwritten).
% HEAD's model_comparison.m (commit 80787bb onwards) adds 'EBMethod','TrustRegion2D', which does
% NOT reproduce the cache (see README "Known discrepancies").
    tbl = data2table(data,0,1); % don't standardize, exclude timeouts

    formula = 'C ~ -1 + V + (-1 + V|S)';
    results_V = fitglme(tbl,formula,'Distribution','Binomial','Link','Probit','FitMethod','Laplace', 'CovariancePattern','diagonal');

    formula = 'C ~ -1 + VTU + (-1 + VTU|S)';
    results_VTU = fitglme(tbl,formula,'Distribution','Binomial','Link','Probit','FitMethod','Laplace', 'CovariancePattern','diagonal');

    formula = 'C ~ -1 + V + RU + (-1 + V + RU|S)';
    results_VRU = fitglme(tbl,formula,'Distribution','Binomial','Link','Probit','FitMethod','Laplace', 'CovariancePattern','diagonal');

    formula = 'C ~ -1 + V + RU + VTU + (-1 + V + RU + VTU|S)';
    results_VTURU = fitglme(tbl,formula,'Distribution','Binomial','Link','Probit','FitMethod','Laplace', 'CovariancePattern','diagonal');

    save results_glme_fig3_nozscore_refit_9b783af results_V results_VTU results_VRU results_VTURU
end
