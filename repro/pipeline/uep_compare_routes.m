function R = uep_compare_routes(derivA, derivB, subj, model)
% UEP_COMPARE_ROUTES  Compare one subject's preprocessing and first-level GLM between two
% DERIV_DIRs, e.g. the compiled-binary run vs an interactive-MATLAB run of the same code.
%   uep_compare_routes('/.../UEP', '/.../UEP/test_matlab', 1, 45)
% Reports max |difference| of realignment parameters, swu* images (all volumes of each run) and
% the first-level beta images, and writes <derivA>/verify/compare_routes_sub<subj>.txt.
if nargin < 3; subj = 1; end
if nargin < 4; model = 45; end
sub = sprintf('sub-%02d', subj);
pa = fullfile(derivA, 'subjects', sub, 'preproc'); pb = fullfile(derivB, 'subjects', sub, 'preproc');
out = fullfile(derivA, 'verify'); if ~exist(out, 'dir'); mkdir(out); end
fid = fopen(fullfile(out, sprintf('compare_routes_%s.txt', sub)), 'w');
say = @(varargin) say2(fid, varargin{:});
say('A = %s\nB = %s\n', pa, pb);
R = struct();
rp = dir(fullfile(pa, 'rp_*.txt'));
R.rp_maxdiff = 0;
for i = 1:numel(rp)
    a = load(fullfile(pa, rp(i).name)); b = load(fullfile(pb, rp(i).name));
    d = max(abs(a(:) - b(:))); R.rp_maxdiff = max(R.rp_maxdiff, d);
    say('%-20s max|diff| = %.3g\n', rp(i).name, d);
end
sw = dir(fullfile(pa, 'swu*.nii'));
R.swu_maxdiff = 0; R.swu_maxrel = 0;
for i = 1:numel(sw)
    a = spm_read_vols(spm_vol(fullfile(pa, sw(i).name))); b = spm_read_vols(spm_vol(fullfile(pb, sw(i).name)));
    d = max(abs(a(:) - b(:))); rel = d / max(abs(a(:)));
    R.swu_maxdiff = max(R.swu_maxdiff, d); R.swu_maxrel = max(R.swu_maxrel, rel);
    say('%-20s max|diff| = %.3g (relative %.3g)\n', sw(i).name, d, rel);
end
ga = fullfile(derivA, 'glmOutput', sprintf('model%d', model), sprintf('subj%d', subj));
gb = fullfile(derivB, 'glmOutput', sprintf('model%d', model), sprintf('subj%d', subj));
be = dir(fullfile(ga, 'beta_*.nii'));
R.beta_maxdiff = 0;
for i = 1:numel(be)
    a = spm_read_vols(spm_vol(fullfile(ga, be(i).name))); b = spm_read_vols(spm_vol(fullfile(gb, be(i).name)));
    m = ~isnan(a) & ~isnan(b);
    d = max(abs(a(m) - b(m))); if isempty(d); d = 0; end
    if d > 1e-6; say('  %s max|diff| = %.3g (max|beta| %.3g)\n', be(i).name, d, max(abs(a(m)))); end
    R.beta_maxdiff = max(R.beta_maxdiff, d);
    R.beta_nan_mismatch = nnz(isnan(a) ~= isnan(b));
end
say('GLM %d: %d beta images, max|diff| = %.3g\n', model, numel(be), R.beta_maxdiff);
A = load(fullfile(ga, 'SPM.mat')); B = load(fullfile(gb, 'SPM.mat'));
Xa = A.SPM.xX.X; Xb = B.SPM.xX.X;
if isequal(size(Xa), size(Xb))
    dX = max(abs(Xa - Xb), [], 1); R.X_maxdiff = max(dX);
    say('design matrix %dx%d, max|diff| = %.3g; names identical = %d\n', size(Xa,1), size(Xa,2), R.X_maxdiff, isequal(A.SPM.xX.name, B.SPM.xX.name));
    [~, o] = sort(dX, 'descend');
    for k = o(1:min(5, nnz(dX > 1e-10)))
        say('  column %-40s max|diff| = %.3g\n', A.SPM.xX.name{k}, dX(k));
    end
else
    say('design matrix sizes differ: %s vs %s\n', mat2str(size(Xa)), mat2str(size(Xb)));
end
say('scans identical = %d\n', isequal(cellstr(A.SPM.xY.P), cellstr(B.SPM.xY.P)));

say('SUMMARY rp %.3g  swu %.3g (rel %.3g)  beta %.3g\n', R.rp_maxdiff, R.swu_maxdiff, R.swu_maxrel, R.beta_maxdiff);
fclose(fid);
end

function say2(fid, varargin)
fprintf(1, varargin{:}); fprintf(fid, varargin{:});
end
