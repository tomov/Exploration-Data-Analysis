function fig2_text_stats()
% The F statistics quoted in the paper text for Fig 2 (p.4) were computed from an earlier fit of
% the same condition probit GLME with z-scored V: results_glme_fig4.mat, committed to the
% authors' repo in 2018 (shipped here as artifacts/behavior/results_glme_fig4_zscored_2018.mat).
% The published Fig 2 PLOT (and HEAD's show_figure('fig:behav')) uses the non-z-scored refit.
% This function runs the coefTest contrasts of fig:behav on the old fit to show that it gives the
% numbers in the text (21.0, 10.8, 17.9, 4.1, 3.4, 0.06).
S = load('results_glme_fig4_zscored_2018.mat', 'results');
r = S.results;
fprintf('%s  (FitMethod %s)\n', char(r.Formula), r.FitMethod);
H = [1 -1 0 0 0 0 0 0; 0 0 1 -1 0 0 0 0; 0 0 0 0 1 -1 0 0; 0 0 0 0 0 0 1 -1; eye(4) zeros(4)];
nm = {'int_RS_vs_SR', 'int_RR_vs_SS', 'slope_RS_vs_SR', 'slope_RR_vs_SS', 'int_RS_vs_0', 'int_SR_vs_0', 'int_RR_vs_0', 'int_SS_vs_0'};
for i = 1:size(H, 1)
    [p, F, d1, d2] = coefTest(r, H(i, :));
    fprintf('%-16s F(%d,%d) = %.3f, p = %.3g\n', nm{i}, d1, d2, F, p);
    repro_record(['F_', nm{i}], F); repro_record(['p_', nm{i}], p);
end
repro_record('F_df2', d2);
end
