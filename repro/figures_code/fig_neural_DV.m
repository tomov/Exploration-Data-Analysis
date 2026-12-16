function fig_neural_DV()
% Fig 5: (A) GLM 2 (code 29) |DV| t-map, p<0.001, cluster-FWE alpha 0.05, negative direction
% (as images/DV_corr.png); (B,C) GLM 2 BIC in ROI #2 (left M1/precentral) vs performance and
% model log-likelihood (original code, show_figure('fig:DV')).
info = uep_map_panel(29, 'DV', 0.001, '-', true, [], fullfile('images', 'DV_corr.png'), struct());
% Peak of the strongest cluster of the FWE map (the paper's Fig 5A peak, left M1/precentral).
% Not "cluster #2": the analyses' ROI #2 indexes the uncorrected extent-100 list built by get_masks
% (Cerebelum_6_L, Precentral_L, Calcarine_L, Precuneus_L), whose order differs from the FWE list.
if ~isempty(info.stat)
    [~, k] = max(abs(info.stat));
    repro_record('peak_DV_x', info.mni(k, 1));
    repro_record('peak_DV_y', info.mni(k, 2));
    repro_record('peak_DV_z', info.mni(k, 3));
    repro_record('peak_DV_t', info.stat(k));
end
repro_record('n_clusters_DV', info.n_clusters);
show_figure('fig:DV');
end
