function datadir = uep_stage_bids(subj, force)
% UEP_STAGE_BIDS  BIDS -> ccnl-fmri layout for one subject.
%
%   datadir = uep_stage_bids(subj)          % subj = 1..31 (BIDS sub-XX, XX = original uepXXX number)
%   datadir = uep_stage_bids(subj, true)    % re-stage even if files exist
%
% Writes  <DERIV_DIR>/subjects/sub-XX/preproc/struct.nii   (gunzipped anat/sub-XX_T1w.nii.gz)
%                                              run00k.nii   (gunzipped func/sub-XX_task-exploration_run-0k_bold.nii.gz)
% for every run k that the original analysis kept (goodRuns in exploration_getSubjectsDirsAndRuns.m).
% BIDS run numbers are the original acquisition order, so run00k == run-0k.
% Every staged run is checked to have 242 volumes (the original nTRs).

if nargin < 2; force = false; end
cfg = repro_config();
assert(~isempty(cfg.bids_dir) && exist(cfg.bids_dir, 'dir') == 7, 'repro:bids', 'BIDS_DIR not set or missing: "%s"', cfg.bids_dir);

EXPT = exploration_expt();
S = EXPT.subject(subj);
datadir = S.datadir;
sub = sprintf('sub-%02d', subj);
bsub = fullfile(cfg.bids_dir, sub);
assert(exist(bsub, 'dir') == 7, 'repro:bids', 'BIDS subject folder missing: %s', bsub);
if ~exist(datadir, 'dir'); mkdir(datadir); end

% structural
t1 = dir(fullfile(bsub, 'anat', sprintf('%s*_T1w.nii.gz', sub)));
assert(numel(t1) >= 1, 'repro:bids', 'no T1w for %s', sub);
if numel(t1) > 1
    warning('repro:bids', '%s has %d T1w images; using %s', sub, numel(t1), t1(1).name);
end
gunzip_to(fullfile(t1(1).folder, t1(1).name), fullfile(datadir, S.structural), force);

% functionals (good runs only)
for i = 1:numel(S.functional)
    k = sscanf(S.functional{i}, 'run%03d.nii');
    f = fullfile(bsub, 'func', sprintf('%s_task-exploration_run-%02d_bold.nii.gz', sub, k));
    assert(exist(f, 'file') == 2, 'repro:bids', 'missing BOLD run %d for %s: %s', k, sub, f);
    out = fullfile(datadir, S.functional{i});
    gunzip_to(f, out, force);
    V = spm_vol(out);
    assert(numel(V) == 242, 'repro:bids', '%s run %d has %d volumes (expected 242)', sub, k, numel(V));
end
fprintf('Staged %s: struct + %d runs -> %s\n', sub, numel(S.functional), datadir);
end

function gunzip_to(src, dst, force)
if exist(dst, 'file') == 2 && ~force
    return
end
tmpd = [dst, '.tmpdir'];
if exist(tmpd, 'dir'); rmdir(tmpd, 's'); end
mkdir(tmpd);
fn = gunzip(src, tmpd);
movefile(fn{1}, dst, 'f');
rmdir(tmpd, 's');
end
