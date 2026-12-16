function fig_neural_corr()
% Supp Fig 7: GLM 1 (code 45) |RU| (negative) and TU (+/-) maps, p<0.001, cluster-FWE alpha 0.05
% (the published panels A,B; the original show_figure('fig:corr') also has RU-TU / TU-RU panels
% from an earlier GLM, which are not in the paper and not reproduced).
d = 'images';
iRU = uep_map_panel(45, 'RU', 0.001, '-',   true, [], fullfile(d, 'RU_corr.png'), struct('title', 'Relative uncertainty (corr.)'));
iTU = uep_map_panel(45, 'TU', 0.001, '+/-', true, [], fullfile(d, 'TU_corr.png'), struct('title', 'Total uncertainty (corr.)'));
repro_record('n_clusters_RU', iRU.n_clusters); repro_record('n_clusters_TU', iTU.n_clusters);
compose_panels({fullfile(d, 'RU_corr.png'), fullfile(d, 'TU_corr.png')}, {'A', 'B'});
end

function compose_panels(files, labels)
figure('Position', [10 10 900 330 * numel(files)], 'Color', 'w');
for i = 1:numel(files)
    subplot(numel(files), 1, i);
    imshow(imread(files{i}), 'InitialMagnification', 'fit');
    text(-0.02, 1.0, labels{i}, 'Units', 'normalized', 'FontSize', 20, 'FontWeight', 'bold', 'HorizontalAlignment', 'right');
end
end
