function fig_neural_TU()
% Fig 4: (A) GLM 1 (code 45) TU t-map, p<0.001 uncorrected, extent >= 100 voxels (as the
% original images/TU_uncorr.png), DLPFC ROI [38 30 34] outlined; (B) ROI betas (original code).
c = [38 30 34];
uep_map_panel(45, 'TU', 0.001, '+/-', false, 100, fullfile('images', 'TU_uncorr.png'), ...
    struct('center', c, 'circle', c, 'radius', 10));
show_figure('fig:TU');
end
