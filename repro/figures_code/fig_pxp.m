function fig_pxp()
% Protected exceedance probability of the 4 behavioral models (paper text: PXP = 1 for the hybrid).
% Original: code/model_comparison_fixed.m (per-subject fixed-effects probit fits, LME = -0.5*BIC,
% mfit bms.m). Cached in work/results_glme_fig3_nozscore_TrustRegion2D_fixed.mat after the first run.
f = 'results_glme_fig3_nozscore_TrustRegion2D_fixed.mat';
if exist(f, 'file')
    S = load(f, 'bics'); bics = S.bics;
    lme = -0.5 * bics;
    [~, ~, xp, pxp, bor] = bms(lme);
else
    data = load_data;
    [~, ~, ~, ~, bics] = model_comparison_fixed(data);  % saves f
    lme = -0.5 * bics;
    [~, ~, xp, pxp, bor] = bms(lme);
end
names = {'softmax', 'Thompson', 'UCB', 'hybrid'};   % column order in model_comparison_fixed: V, VTU, VRU, VTURU
for i = 1:4
    fprintf('%-10s PXP = %.4f  XP = %.4f\n', names{i}, pxp(i), xp(i));
    repro_record(['pxp_', names{i}], pxp(i));
end
repro_record('bor', bor);
figure('Visible', 'off'); bar(pxp); set(gca, 'XTickLabel', names); ylabel('Protected exceedance probability');
end
