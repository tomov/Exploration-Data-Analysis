function work = uep_prepare_work()
% UEP_PREPARE_WORK  Create the working directory the original code expects as cwd
% and populate it with its relative-path inputs:
%   data.csv                          (behavioral trial table; see uep_make_datacsv)
%   results_glme_fig3_nozscore.mat    (canonical behavioral fit; copied from artifacts/ unless present)
%   other cached behavioral/simulation .mat files from artifacts/behavior (copied if absent)
%   masks/mask.nii, images/figure1Aleft.png
% Returns the path and cd's into it.

cfg = repro_config();
work = cfg.work_dir;
if ~exist(work, 'dir'); mkdir(work); end
if ~exist(fullfile(work, 'masks'), 'dir'); mkdir(fullfile(work, 'masks')); end
if ~exist(fullfile(work, 'images'), 'dir'); mkdir(fullfile(work, 'images')); end
copy_if_absent(fullfile(cfg.code_dir, 'masks', 'mask.nii'), fullfile(work, 'masks', 'mask.nii'));
copy_if_absent(fullfile(cfg.code_dir, 'images', 'figure1Aleft.png'), fullfile(work, 'images', 'figure1Aleft.png'));

% cached behavioral artifacts (tier A). Anything already in work/ (e.g. a recompute) wins.
% results_glme_fig3_nozscore.mat (authors' fit) is ALWAYS the canonical input of the fMRI GLMs.
% With UEP_USE_CACHE=0 nothing else is copied, so figure code recomputes its intermediates.
% UEP_BEHAV_FIT=refit uses the maximum-likelihood refit from repro('behavior','refit_fig3')
% (work/recompute/results_glme_fig3_nozscore_refit_bestfit.mat) instead -- a fully from-raw run.
% Use a fresh DERIV_DIR when switching (an existing work/ copy is never overwritten).
src = fullfile(cfg.artifact_dir, 'behavior', 'results_glme_fig3_nozscore.mat');
if strcmpi(getenv('UEP_BEHAV_FIT'), 'refit')
    src = fullfile(work, 'recompute', 'results_glme_fig3_nozscore_refit_bestfit.mat');
    assert(exist(src, 'file') == 2, 'repro:missing', 'UEP_BEHAV_FIT=refit but %s is missing: run repro(''behavior'',''refit_fig3'') first', src);
end
copy_if_absent(src, fullfile(work, 'results_glme_fig3_nozscore.mat'));
% Tier B (BIDS derivative <dataset>/derivatives/uep-repro, or UEP_TIERB_DIR): the full result .mat
% files, ROI masks, group-level con dirs and first-level contrasts of the paper's GLMs. Nothing that
% already exists in DERIV_DIR is replaced. First-level subject dirs are symlinked (read-only use:
% group contrasts, ROI extraction); group con dirs and work files are copied (they may be rewritten).
if cfg.use_cache && ~isempty(cfg.tierb_dir) && exist(cfg.tierb_dir, 'dir')
    seed_from_tierb(cfg, work);
end
if cfg.use_cache
    d = dir(fullfile(cfg.artifact_dir, 'behavior', '*.mat'));
    for i = 1:numel(d)
        copy_if_absent(fullfile(d(i).folder, d(i).name), fullfile(work, d(i).name));
    end
end
% cached neural artifacts (tier A), e.g. ROI betas / decoder summaries
if cfg.use_cache
    d = dir(fullfile(cfg.artifact_dir, 'neural', '*.mat'));
    for i = 1:numel(d)
        copy_if_absent(fullfile(d(i).folder, d(i).name), fullfile(work, d(i).name));
    end
end

% cached group maps (tier A): artifacts/neural/glmOutput/model<m>/{contrasts.mat, con<k>/spmT_0001.nii.gz}
% are unpacked into DERIV/glmOutput when that GLM's group results are absent (never overwrites).
if cfg.use_cache
    g = fullfile(cfg.artifact_dir, 'neural', 'glmOutput');
    d = dir(fullfile(g, 'model*'));
    for i = 1:numel(d)
        dst = fullfile(cfg.model_dir, d(i).name);
        if exist(fullfile(dst, 'contrasts.mat'), 'file'); continue; end
        if ~exist(dst, 'dir'); mkdir(dst); end
        copy_if_absent(fullfile(g, d(i).name, 'contrasts.mat'), fullfile(dst, 'contrasts.mat'));
        cs = dir(fullfile(g, d(i).name, 'con*'));
        cs = cs([cs.isdir]);   % 'con*' also matches contrasts.mat
        for j = 1:numel(cs)
            od = fullfile(dst, cs(j).name); if ~exist(od, 'dir'); mkdir(od); end
            z = dir(fullfile(cs(j).folder, cs(j).name, '*.nii.gz'));
            for k = 1:numel(z)
                if ~exist(fullfile(od, strrep(z(k).name, '.gz', '')), 'file')
                    gunzip(fullfile(z(k).folder, z(k).name), od);
                end
            end
            % SPM.mat (smoothness/RESELs, needed for cluster-FWE thresholds) and other small files
            o = dir(fullfile(cs(j).folder, cs(j).name, '*.mat'));
            for k = 1:numel(o)
                copy_if_absent(fullfile(o(k).folder, o(k).name), fullfile(od, o(k).name));
            end
        end
    end
end

if ~exist(fullfile(work, 'data.csv'), 'file')
    tmp = fullfile(work, sprintf('data.csv.tmp%d', feature('getpid')));
    uep_make_datacsv(tmp);
    movefile(tmp, fullfile(work, 'data.csv'));    % atomic w.r.t. parallel jobs
    movefile([tmp, '.provenance.txt'], fullfile(work, 'data.csv.provenance.txt'));
end
cd(work);
end

function copy_if_absent(src, dst)
if exist(src, 'file') && ~exist(dst, 'file')
    tmp = sprintf('%s.tmp%d', dst, feature('getpid'));
    copyfile(src, tmp);
    movefile(tmp, dst);
end
end

function seed_from_tierb(cfg, work)
tb = cfg.tierb_dir;
d = dir(fullfile(tb, 'work', '*.mat'));
for i = 1:numel(d)
    copy_if_absent(fullfile(d(i).folder, d(i).name), fullfile(work, d(i).name));
end
d = dir(fullfile(tb, 'work', 'masks', '*.nii'));
for i = 1:numel(d)
    copy_if_absent(fullfile(d(i).folder, d(i).name), fullfile(work, 'masks', d(i).name));
end
ms = dir(fullfile(tb, 'glmOutput', 'model*'));
ms = ms([ms.isdir]);
for i = 1:numel(ms)
    src = fullfile(ms(i).folder, ms(i).name); dst = fullfile(cfg.model_dir, ms(i).name);
    if ~exist(dst, 'dir'); mkdir(dst); end
    copy_if_absent(fullfile(src, 'contrasts.mat'), fullfile(dst, 'contrasts.mat'));
    sub = dir(src); sub = sub([sub.isdir] & ~startsWith({sub.name}, '.'));
    for j = 1:numel(sub)
        s = fullfile(src, sub(j).name); t = fullfile(dst, sub(j).name);
        if startsWith(sub(j).name, 'subj')
            if exist(t, 'dir') || exist(t, 'file'); continue; end
            if isunix
                system(sprintf('ln -s "%s" "%s"', s, t));
            else
                copyfile(s, t);
            end
        elseif startsWith(sub(j).name, 'con')
            if ~exist(t, 'dir'); mkdir(t); end
            f = dir(s); f = f(~[f.isdir]);
            for k = 1:numel(f)
                copy_if_absent(fullfile(s, f(k).name), fullfile(t, f(k).name));
            end
        end
    end
end
fprintf('[uep_prepare_work] seeded from tier B: %s\n', tb);
end
