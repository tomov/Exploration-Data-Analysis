function uep_selftest(subj)
% UEP_SELFTEST  ~10-minute check that the SPM pieces used by preprocessing / GLMs / contrasts work in
% this MATLAB or compiled runtime, without running the multi-hour pipeline:
%   (1) unified segmentation of the subject's T1w with the TPMs (same job as ccnl_fmri_preproc)
%   (2) spm_imcalc skull strip, (3) spm_jobman batch init, (4) Statistics Toolbox GLME predict on the
%   cached behavioral fit (get_latents assertion), (5) image toolbox immse.
% Writes into <DERIV_DIR>/selftest/.
if nargin < 1; subj = 1; end
cfg = repro_config();
d = fullfile(cfg.deriv_dir, 'selftest'); if exist(d, 'dir'); rmdir(d, 's'); end; mkdir(d);
sub = sprintf('sub-%02d', subj);
t1 = dir(fullfile(cfg.bids_dir, sub, 'anat', '*_T1w.nii.gz'));
fn = gunzip(fullfile(t1(1).folder, t1(1).name), d);
movefile(fn{1}, fullfile(d, 'struct.nii'));
fprintf('[selftest] SPM dir: %s (%s)\n', spm('Dir'), spm('Ver'));
assert(exist(fullfile(spm('Dir'), 'tpm', 'TPM.nii'), 'file') == 2, 'TPM.nii not found under spm(''Dir'')');
job = [];
ngaus  = [1 1 2 3 4 2]; native = [1 1 1 0 0 0];
for c = 1:6
    job.tissue(c).tpm = {fullfile(spm('dir'), 'tpm', sprintf('TPM.nii,%d', c))};
    job.tissue(c).ngaus = ngaus(c); job.tissue(c).native = [native(c) 0]; job.tissue(c).warped = [0 0];
end
job.channel.biasreg = 0.001; job.channel.biasfwhm = 60; job.channel.write = [0 1];
job.warp.mrf = 1; job.warp.cleanup = 1; job.warp.fwhm = 0; job.warp.affreg = 'mni';
job.warp.reg = [0 0.001 0.5 0.05 0.2]; job.warp.samp = 3; job.warp.write = [0 1];
job.channel.vols{1} = fullfile(d, 'struct.nii');
t0 = tic; vout = spm_preproc_run(job); fprintf('[selftest] segmentation OK (%.1f min)\n', toc(t0)/60);
for i = 1:3; Vi(i) = spm_vol(vout.tiss(i).c{1}); end %#ok<AGROW>
Vi(4) = spm_vol(vout.channel.biascorr{1});
spm_imcalc(Vi, fullfile(d, 'Brain.nii'), '(i1 + i2 + i3) .* i4'); fprintf('[selftest] imcalc OK\n');
def = spm_get_defaults; job = []; job.woptions = def.normalise.write; job.woptions.vox = [1 1 1];
job.subj.resample{1} = fullfile(d, 'Brain.nii'); job.subj.def{1} = vout.fordef{1};
spm_run_norm(job); fprintf('[selftest] normalise write OK\n');
spm('defaults', 'fmri'); spm_jobman('initcfg'); fprintf('[selftest] spm_jobman initcfg OK\n');
work = uep_prepare_work(); %#ok<NASGU>
data = load_data;
[V, RU, TU, VTU, DV] = get_latents(data, subj, data(subj).run == 1 & ~data(subj).timeout, 'abs'); %#ok<ASGLU>
fprintf('[selftest] get_latents (GLME predict) OK: %d trials, mean |DV| = %.3f\n', numel(DV), mean(DV));
fprintf('[selftest] immse OK: %g\n', immse([1 2 3], [1 2 3]));
fprintf('[selftest] ALL OK\n');
end
