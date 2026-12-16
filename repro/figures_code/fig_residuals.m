function fig_residuals()
% Text (Results, "residual variance"): correlation between the squared GLM 2 residuals 5 s after
% trial onset and TU^2, Fisher-z, one-sample t-test across subjects, per |DV| ROI.
% The paper reports ROI #2 (left M1 / precentral): t(30) = 2.06, p = 0.05.
% Input: univariate_decoder_residuals2_*.mat from uep_neural('residuals') (same arguments as the
% original call).
f = dir('univariate_decoder_residuals2_roiglm29_DV_glm29_DV_*.mat');
assert(~isempty(f), 'repro:missing', 'run repro(''neural'',''residuals'') first');
S = load(f(1).name, 'ts', 'ps', 'dfs', 'region', 'corr_zrs');
roi = 2;
fprintf('residual variance ~ TU^2 per ROI:\n');
for c = 1:numel(S.ts)
    rn = ''; if isfield(S, 'region') && numel(S.region) >= c; rn = S.region{c}; end
    fprintf('  ROI %d %-30s t(%d) = %.4f, p = %.4f\n', c, rn, S.dfs(c), S.ts(c), S.ps(c));
end
repro_record('t', S.ts(roi)); repro_record('p', S.ps(roi)); repro_record('df', S.dfs(roi));
figure('Position', [10 10 360 300], 'Color', 'w');
z = S.corr_zrs(roi, :);
bar(1, mean(z), 'FaceColor', [0.7 0.7 0.7]); hold on;
errorbar(1, mean(z), std(z) / sqrt(numel(z)), 'k', 'LineWidth', 1.5);
plot(1 + 0.15 * (rand(size(z)) - 0.5), z, 'k.');
set(gca, 'XTick', 1, 'XTickLabel', {'left M1 (ROI #2)'});
ylabel('Fisher z of corr(residual^2, TU^2)');
title(sprintf('t(%d) = %.2f, p = %.3f', S.dfs(roi), S.ts(roi), S.ps(roi)));
end
