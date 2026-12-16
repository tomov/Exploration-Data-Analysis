function uep_con_group(model, subjects)
% UEP_CON_GROUP  Group-level one-sample t-tests only, from existing first-level con_*.nii (tier B).
% This is the "Group-level analysis" half of external/ccnl-fmri/ccnl_fmri_con.m, verbatim, without the
% first half (which recomputes the subject contrasts from beta images that tier B does not ship).
% Contrast names/order come from glmOutput/model<m>/contrasts.mat. Writes only glmOutput/model<m>/con<k>.
%   repro('con_group', 45)
cfg = repro_config();
if nargin < 2 || isempty(subjects); subjects = 1:cfg.nsubjects; end
model = subj_or_num(model);
EXPT = exploration_expt();
uep_prepare_work();
modeldir0 = fullfile(EXPT.modeldir, ['model', num2str(model)]);
C = load(fullfile(modeldir0, 'contrasts.mat'), 'contrasts'); contrasts = C.contrasts;
for s = subjects
    for j = 1:numel(contrasts)
        f = fullfile(modeldir0, ['subj', num2str(s)], sprintf('con_%04d.nii', j));
        assert(exist(f, 'file') == 2, 'repro:missing', 'missing first-level contrast %s', f);
    end
end
cdir = pwd;
spm('defaults', 'fmri');
spm_jobman('initcfg');
for j = 1:length(contrasts)
    modeldir = fullfile(modeldir0, ['con', num2str(j)]);
    if isdir(modeldir); rmdir(modeldir, 's'); end
    mkdir(modeldir);
    cd(modeldir)
    job = struct();
    job.dir{1} = modeldir;
    job.multi_cov = []; job.globalc.g_omit = 1;
    job.globalm.glonorm = 1; job.globalm.gmsca.gmsca_no = 1;
    job.masking.tm.tm_none = 1; job.masking.em{1} = [];
    job.cov = [];
    con = sprintf('con_%04d.nii', j);
    for s = 1:length(subjects)
        job.des.t1.scans{s} = fullfile(modeldir0, ['subj', num2str(subjects(s))], con);
    end
    out = spm_run_factorial_design(job);
    load(out.spmmat{1});
    SPM = spm_spm(SPM);
    matlabbatch = [];
    matlabbatch{1}.spm.stats.con.spmmat{1} = fullfile(modeldir, 'SPM.mat');
    matlabbatch{1}.spm.stats.con.delete = 1;
    for i = 1:length(SPM.xX.name)
        convec = zeros(size(SPM.xX.name)); convec(i) = 1;
        matlabbatch{1}.spm.stats.con.consess{1}.tcon.name = [contrasts{j}, ', ', SPM.xX.name{i}];
        matlabbatch{1}.spm.stats.con.consess{1}.tcon.convec = convec';
        matlabbatch{1}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
    end
    spm_jobman('run', matlabbatch);
    cd(cdir);
end
fid = fopen(fullfile(modeldir0, '.con_done'), 'w');
fprintf(fid, 'group-only (uep_con_group) %s subjects %s\n', datestr(now), mat2str(subjects)); fclose(fid);
end

function v = subj_or_num(v)
if ischar(v) || isstring(v); v = str2double(v); end
end
