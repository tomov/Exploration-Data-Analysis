function uep_preprocess(subj)
% UEP_PREPROCESS  Stage BIDS data and run the ORIGINAL ccnl_fmri_preproc for one subject.
%
% Resumable: a subject with <preproc>/.preproc_done is skipped. A subject whose
% previous attempt died midway is wiped and restarted (realignment rewrites
% NIfTI headers in place, so partial state cannot be resumed safely).
%
% Outputs (as in the original): swurun00k.nii, rp_run00k.txt, wBrain.nii, Brain.nii,
% mean.nii, meanurun001.nii, c1-3/m struct images, y_struct.nii.
% Unless UEP_KEEP_INTERMEDIATE=1, the large intermediates run00k.nii (re-stageable
% from BIDS), urun00k.nii and wurun00k.nii are deleted afterwards; no later
% stage of the paper reads them.

cfg = repro_config();
EXPT = exploration_expt();
S = EXPT.subject(subj);
done = fullfile(S.datadir, '.preproc_done');
if exist(done, 'file')
    fprintf('sub-%02d already preprocessed (%s). Skipping.\n', subj, done);
    return
end
if exist(S.datadir, 'dir')
    fprintf('Removing incomplete preprocessing in %s\n', S.datadir);
    rmdir(S.datadir, 's');
end
t0 = tic;
uep_stage_bids(subj, true);

cdir = pwd;
cleanupObj = onCleanup(@() cd(cdir));
% ccnl_fmri_preproc writes mean.nii to the cwd and then movefile()s it into S.datadir, so the cwd
% must be (a) per subject (parallel tasks) and (b) NOT S.datadir itself (movefile onto itself fails).
wd = fullfile(fileparts(S.datadir), 'preproc_cwd');
if ~exist(wd, 'dir'); mkdir(wd); end
cd(wd);
fprintf('SPM version: %s\n', spm('Ver'));
[~, r] = spm('Ver'); fprintf('SPM release: %s\n', r);
ccnl_fmri_preproc(EXPT, subj);

% verify
for i = 1:numel(S.functional)
    f = fullfile(S.datadir, ['swu', S.functional{i}]);
    assert(exist(f, 'file') == 2, 'missing %s', f);
    V = spm_vol(f);
    assert(numel(V) == 242, '%s has %d volumes', f, numel(V));
    assert(exist(spm_file(fullfile(S.datadir, S.functional{i}), 'prefix', 'rp_', 'ext', 'txt'), 'file') == 2);
end
assert(exist(fullfile(S.datadir, 'wBrain.nii'), 'file') == 2);

if ~cfg.keep_intermediate
    for i = 1:numel(S.functional)
        for pre = {'', 'u', 'wu'}
            f = fullfile(S.datadir, [pre{1}, S.functional{i}]);
            if exist(f, 'file'); delete(f); end
        end
    end
end
cd(cdir); if exist(wd, 'dir'); rmdir(wd, 's'); end
fid = fopen(done, 'w');
fprintf(fid, 'finished %s\nSPM %s\nMATLAB %s\nruntime_min %.1f\n', datestr(now), spm('Ver'), version, toc(t0)/60);
fclose(fid);
fprintf('sub-%02d preprocessing done in %.1f min\n', subj, toc(t0)/60);
end
