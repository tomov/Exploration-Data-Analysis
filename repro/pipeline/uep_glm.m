function uep_glm(model, subj, fake)
% UEP_GLM  First-level GLM for one subject with the ORIGINAL ccnl_fmri_glm + exploration_create_multi.
%   Paper GLM 1 = code 45, GLM 2 = 29, GLM 2A = 71 (RT control: 72), Supp Fig 9 = 67 (|RU|), 68 (TU), 69 (|V|).
%   GLM 36 is only needed for the VIF figure (design only; use uep_glm(36,s) or ccnl_vifs).
% fake = true: design specification only (SPM.mat, no estimation) -- enough for VIFs (GLM 36).
% Resumable: skipped if glmOutput/model<m>/subj<s>/.glm_done exists.
if nargin < 3; fake = false; end
EXPT = exploration_expt();
cfg = repro_config();
S = EXPT.subject(subj);
assert(exist(fullfile(S.datadir, '.preproc_done'), 'file') == 2, 'repro:glm', ...
    'sub-%02d is not preprocessed (%s missing). Run repro(''preprocess'',%d) first.', subj, fullfile(S.datadir, '.preproc_done'), subj);
done = fullfile(cfg.model_dir, sprintf('model%d', model), sprintf('subj%d', subj), '.glm_done');
if fake; done = strrep(done, '.glm_done', '.design_done'); end
if exist(done, 'file'); fprintf('GLM %d subj %d already done; skipping.\n', model, subj); return; end
uep_prepare_work();   % cwd = work dir with data.csv + results_glme_fig3_nozscore.mat (read by create_multi/get_latents)
t0 = tic;
ccnl_fmri_glm(EXPT, model, subj, fake);
fid = fopen(done, 'w'); fprintf(fid, 'finished %s\nSPM %s\nMATLAB %s\nruntime_min %.1f\n', datestr(now), spm('Ver'), version, toc(t0)/60); fclose(fid);
fprintf('GLM %d subj %d done in %.1f min\n', model, subj, toc(t0)/60);
end
