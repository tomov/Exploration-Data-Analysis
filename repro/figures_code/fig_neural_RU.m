function fig_neural_RU()
% Fig 3: (A) GLM 1 (code 45) |RU| t-map, p<0.001 uncorrected, extent >= 100 voxels (as the
% original images/RU_uncorr.png), RLPFC ROI [36 56 -8] outlined; (B) ROI betas (original code).
c = [36 56 -8];
uep_map_panel(45, 'RU', 0.001, '+/-', false, 100, fullfile('images', 'RU_uncorr.png'), ...
    struct('center', c, 'circle', c, 'radius', 10));
show_figure('fig:RU');
end
