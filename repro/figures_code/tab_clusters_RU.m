function tab_clusters_RU()
% Supplementary cluster table for RU (GLM code 45). Same call as the original show_figure('tab:RU'):
%   ccnl_results_table('HarvardOxford-maxprob-thr0', 'peak', EXPT, 45, 'RU', 0.001, '-', 0.05, 20, 3, true)
% (prints the LaTeX rows); additionally writes the table as TSV and records the peaks.
% NOTE (README, Known discrepancies): the published tables merged labels from several atlases by
% hand; only the atlas used in the final code is run here.
T = ccnl_results_table('HarvardOxford-maxprob-thr0', 'peak', exploration_expt(), 45, 'RU', 0.001, '-', 0.05, 20, 3, true);
cfg = repro_config();
fid = fopen(fullfile(cfg.fig_dir, 'tab_clusters_RU.tsv'), 'w');
fprintf(fid, 'sign\tregion\tBA\textent\tt\tx\ty\tz\n');
for i = 1:size(T, 1)
    r = T{i, 2}; if iscell(r); r = strjoin(r, ' / '); end
    ba = T{i, 3}; if isnumeric(ba); ba = num2str(ba); end
    fprintf(fid, '%s\t%s\t%s\t%d\t%.3f\t%d\t%d\t%d\n', T{i, 1}, r, ba, T{i, 4}, T{i, 5}, T{i, 6}, T{i, 7}, T{i, 8});
    repro_record(sprintf('peak%d_t', i), T{i, 5});
    repro_record(sprintf('peak%d_extent', i), T{i, 4});
    repro_record(sprintf('peak%d_mni', i), [T{i, 6}, T{i, 7}, T{i, 8}]);
end
fclose(fid);
repro_record('n_clusters', size(T, 1));
end
