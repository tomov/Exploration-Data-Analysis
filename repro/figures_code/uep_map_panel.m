function info = uep_map_panel(model, contrast, p, direct, fwe, extent, outpng, opts)
% UEP_MAP_PANEL  Threshold a group t-map exactly as the paper's bspmview screenshots were
% thresholded (via ccnl_extract_clusters, the bspmview-derived cluster code of ccnl-fmri) and
% render it headlessly with uep_render_map.
%
%   info = uep_map_panel(45, 'RU', 0.001, '+/-', false, 100, 'images/RU_uncorr.png', opts)
%
% fwe = true  -> cluster-FWE correction (alpha 0.05), extent ignored
% fwe = false -> uncorrected voxel threshold p with minimum cluster extent `extent` voxels
% opts are passed to uep_render_map (center, circle, radius, title, views).
% Returns peak table info (mni, stat, extent, region) of the surviving clusters.
if nargin < 8; opts = struct(); end
EXPT = exploration_expt();
if fwe
    [V, Y, ~, CI, region, ext, stat, mni] = ccnl_extract_clusters(EXPT, model, contrast, p, direct, 0.05, 20, 1, true);
else
    [V, Y, ~, CI, region, ext, stat, mni] = ccnl_extract_clusters(EXPT, model, contrast, p, direct, 0.05, 20, 1, false, extent);
end
Ythr = Y .* (CI > 0);
switch direct
    case '+', Ythr(Ythr < 0) = 0;
    case '-', Ythr(Ythr > 0) = 0;
end
opts.V = V;
[d, ~] = fileparts(outpng); if ~isempty(d) && ~exist(d, 'dir'); mkdir(d); end
uep_render_map(Ythr, outpng, opts);
info = struct('model', model, 'contrast', contrast, 'p', p, 'direct', direct, 'fwe', fwe, ...
    'extent_min', extent, 'n_clusters', numel(ext), 'mni', mni, 'stat', stat, 'extent', ext);
info.region = region;
fprintf('[uep_map_panel] GLM %d %s: %d clusters -> %s\n', model, contrast, numel(ext), outpng);
end
