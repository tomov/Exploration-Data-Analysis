function fig_glm2a_bms()
% SI "GLM 2A": Bayesian model selection (ccnl_bic + mfit bms) of GLM 2 (|DV|, code 29) vs
% GLM 2A (|DV| + RT, code 71) vs RT only (code 72) within the |DV| clusters (cluster-FWE).
% Input: glm_bic_bms.mat from uep_neural('glm2a_bms') (the original glm_bic_bms.m script).
assert(exist('glm_bic_bms.mat', 'file') == 2, 'repro:missing', 'run repro(''neural'',''glm2a_bms'') first');
S = load('glm_bic_bms.mat', 'pxps', 'region', 'glms');
disp(table(S.region, S.pxps));
for c = 1:size(S.pxps, 1)
    for g = 1:numel(S.glms)
        repro_record(sprintf('pxp_roi%d_glm%d', c, S.glms(g)), S.pxps(c, g));
    end
end
figure('Position', [10 10 600 300], 'Color', 'w');
bar(S.pxps); legend(arrayfun(@(g) sprintf('GLM %d', g), S.glms, 'UniformOutput', false), 'Location', 'bestoutside');
set(gca, 'XTick', 1:numel(S.region), 'XTickLabel', S.region, 'TickLabelInterpreter', 'none'); xtickangle(30);
ylabel('protected exceedance probability'); title('GLM 29 (|DV|) vs 71 (|DV| + RT) vs 72 (RT)');
end
