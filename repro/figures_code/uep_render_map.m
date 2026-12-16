function outpng = uep_render_map(tmap, outpng, opts)
% UEP_RENDER_MAP  Headless, scripted replacement for the bspmview screenshots of the paper.
%
%   uep_render_map(Y_or_file, outpng, opts)
%
% Y_or_file : thresholded statistic volume (3-D array on the GLM's 2 mm grid; 0 = not shown)
%             or a NIfTI filename. If an array, opts.V (spm_vol of the map) must be given.
% opts fields (all optional):
%   V       spm_vol struct of the map (required if Y is an array)
%   center  MNI [x y z] of the crosshair / slices (default: peak |t|)
%   circle  MNI [x y z] of an ROI to outline (radius opts.radius mm, default 10)
%   title   char
%   clim    [tmin tmax] for the color scale (default [thr max|t|])
%   views   cellstr subset of {'sagittal','coronal','axial'} (default all three)
%
% Rendering: SPM12 canonical avg152T1 as grey background, positive t in hot colours and
% negative t in cool colours (like bspmview's default two-sided display), three orthogonal
% sections through `center`. Produces a PNG only (the figure wrappers compose panels).

if nargin < 3; opts = struct(); end
if ischar(tmap)
    V = spm_vol(tmap); Y = spm_read_vols(V);
else
    Y = tmap; V = opts.V;
end
Y(isnan(Y)) = 0;
if ~isfield(opts, 'views'); opts.views = {'sagittal', 'coronal', 'axial'}; end
if ~isfield(opts, 'radius'); opts.radius = 10; end
if ~isfield(opts, 'title'); opts.title = ''; end

% background on the map grid
bgfile = fullfile(spm('Dir'), 'canonical', 'avg152T1.nii');
Vbg = spm_vol(bgfile);
[i1, i2, i3] = ndgrid(1:V.dim(1), 1:V.dim(2), 1:V.dim(3));
xyz = V.mat * [i1(:) i2(:) i3(:) ones(numel(i1), 1)]';
vb = Vbg.mat \ xyz;
B = reshape(spm_sample_vol(Vbg, vb(1,:), vb(2,:), vb(3,:), 1), V.dim);

if ~isfield(opts, 'center') || isempty(opts.center)
    [~, k] = max(abs(Y(:)));
    [a, b, c] = ind2sub(size(Y), k);
    m = V.mat * [a b c 1]'; opts.center = m(1:3)';
end
cv = round(V.mat \ [opts.center(:); 1]); cv = min(max(cv(1:3), 1), V.dim(:));
mx = max(abs(Y(:)));
if ~isfield(opts, 'clim') || isempty(opts.clim)
    nz = abs(Y(Y ~= 0)); thr = 0; if ~isempty(nz); thr = min(nz); end
    opts.clim = [thr, max(mx, thr + eps)];
end

nv = numel(opts.views);
f = figure('Visible', 'off', 'Color', 'k', 'Position', [10 10 300 * nv 330]);
hot_ = hot(256); cool_ = flipud(winter(256));
for vi = 1:nv
    ax = axes('Parent', f, 'Position', [(vi-1)/nv 0.08 1/nv 0.84]); %#ok<LAXES>
    switch opts.views{vi}
        case 'sagittal', bs = squeeze(B(cv(1), :, :))'; ts = squeeze(Y(cv(1), :, :))'; h = [2 3];
        case 'coronal',  bs = squeeze(B(:, cv(2), :))'; ts = squeeze(Y(:, cv(2), :))'; h = [1 3];
        case 'axial',    bs = squeeze(B(:, :, cv(3)))'; ts = squeeze(Y(:, :, cv(3)))'; h = [1 2];
    end
    bsn = (bs - min(bs(:))) / max(eps, max(bs(:)) - min(bs(:)));
    rgb = repmat(bsn, [1 1 3]);
    rgb = overlay(rgb, ts, opts.clim, hot_, 1);
    rgb = overlay(rgb, -ts, opts.clim, cool_, 1);
    image(ax, rgb); axis(ax, 'image', 'off'); set(ax, 'YDir', 'normal'); hold(ax, 'on');
    % crosshair
    plot(ax, [cv(h(1)) cv(h(1))], [1 size(rgb, 1)], ':', 'Color', [0.3 0.7 1]);
    plot(ax, [1 size(rgb, 2)], [cv(h(2)) cv(h(2))], ':', 'Color', [0.3 0.7 1]);
    if isfield(opts, 'circle') && ~isempty(opts.circle)
        cc = V.mat \ [opts.circle(:); 1];
        rr = opts.radius / abs(V.mat(1,1));
        th = linspace(0, 2*pi, 200);
        plot(ax, cc(h(1)) + rr*cos(th), cc(h(2)) + rr*sin(th), '-', 'Color', [1 1 1], 'LineWidth', 1.5);
    end
    if strcmp(opts.views{vi}, 'axial') || strcmp(opts.views{vi}, 'coronal')
        text(ax, 3, size(rgb,1) - 3, 'L', 'Color', 'w', 'VerticalAlignment', 'top', 'FontSize', 9);
    end
    lbl = {'x', 'y', 'z'}; d = setdiff(1:3, h);
    text(ax, size(rgb,2) - 2, 4, sprintf('%s = %d', lbl{d}, round(opts.center(d))), 'Color', 'w', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 9);
end
% colour bars
cb = axes('Parent', f, 'Position', [0.3 0.02 0.4 0.035]);
img = [fliplr(reshape(cool_, 1, 256, 3)), reshape(hot_, 1, 256, 3)];
image(cb, img); axis(cb, 'off');
text(cb, 0, 1, sprintf('-%.1f', opts.clim(2)), 'Color', 'w', 'HorizontalAlignment', 'right', 'FontSize', 8);
text(cb, 512, 1, sprintf('%.1f', opts.clim(2)), 'Color', 'w', 'HorizontalAlignment', 'left', 'FontSize', 8);
text(cb, 256, -1, sprintf('|t| > %.2f', opts.clim(1)), 'Color', 'w', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
if ~isempty(opts.title)
    annotation(f, 'textbox', [0 0.92 1 0.08], 'String', opts.title, 'Color', 'w', 'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', 'FontSize', 11, 'Interpreter', 'none');
end
set(f, 'InvertHardcopy', 'off', 'PaperPositionMode', 'auto');
print(f, outpng, '-dpng', '-r150');
close(f);
end

function rgb = overlay(rgb, t, clim, cmap, alpha)
m = t >= clim(1) & t > 0;
if ~any(m(:)); return; end
x = (min(t, clim(2)) - clim(1)) / max(eps, clim(2) - clim(1));
idx = 1 + round(x * 255); idx(~m) = 1;
for c = 1:3
    ch = rgb(:,:,c); col = reshape(cmap(idx, c), size(t));
    ch(m) = (1 - alpha) * ch(m) + alpha * col(m);
    rgb(:,:,c) = ch;
end
end
