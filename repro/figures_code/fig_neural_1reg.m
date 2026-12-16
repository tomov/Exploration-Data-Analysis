function fig_neural_1reg()
% Supp Fig 9: single-regressor GLMs, p<0.001 uncorrected, extent >= 100 (as the original
% images/RU_67_uncorr.png, TU_68_uncorr.png, V_69_uncorr.png):
%   A |RU| alone (code GLM 67), B TU alone (68), C |V| alone (69).
d = 'images';
spec = {67, 'RU', 'RU_67_uncorr.png', 'Relative uncertainty alone (uncorr.)'
        68, 'TU', 'TU_68_uncorr.png', 'Total uncertainty alone (uncorr.)'
        69, 'V',  'V_69_uncorr.png',  'Value difference alone (uncorr.)'};
files = {};
for i = 1:size(spec, 1)
    info = uep_map_panel(spec{i,1}, spec{i,2}, 0.001, '+/-', false, 100, fullfile(d, spec{i,3}), struct('title', spec{i,4}));
    repro_record(sprintf('n_clusters_%d', spec{i,1}), info.n_clusters);
    files{end+1} = fullfile(d, spec{i,3}); %#ok<AGROW>
end
figure('Position', [10 10 900 990], 'Color', 'w');
lab = 'ABC';
for i = 1:numel(files)
    subplot(numel(files), 1, i);
    imshow(imread(files{i}), 'InitialMagnification', 'fit');
    text(-0.02, 1.0, lab(i), 'Units', 'normalized', 'FontSize', 20, 'FontWeight', 'bold', 'HorizontalAlignment', 'right');
end
end
