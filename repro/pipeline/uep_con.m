function uep_con(model, subjects)
% UEP_CON  Subject contrasts + group-level one-sample t-tests (original ccnl_fmri_con).
% Default subjects = 1:31 (all subjects, as in the paper). Every first level must exist.
cfg = repro_config();
if nargin < 2 || isempty(subjects); subjects = 1:cfg.nsubjects; end
EXPT = exploration_expt();
for s = subjects
    f = fullfile(cfg.model_dir, sprintf('model%d', model), sprintf('subj%d', s), '.glm_done');
    assert(exist(f, 'file') == 2, 'repro:con', 'GLM %d subject %d not finished (%s)', model, s, f);
end
uep_prepare_work();
ccnl_fmri_con(EXPT, model, uep_contrasts(model), subjects);
fid = fopen(fullfile(cfg.model_dir, sprintf('model%d', model), '.con_done'), 'w');
fprintf(fid, 'finished %s subjects %s\n', datestr(now), mat2str(subjects)); fclose(fid);
end
