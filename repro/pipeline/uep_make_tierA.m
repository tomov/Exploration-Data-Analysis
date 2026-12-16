function uep_make_tierA()
% UEP_MAKE_TIERA  Collect the small neural intermediates every neural figure reads into
% artifacts/neural (tier A, in the repo):
%   glmOutput/model<m>/contrasts.mat, con<k>/{spmT_0001.nii.gz, SPM.mat, mask.nii.gz} for the maps
%   in the paper; trimmed copies (only the variables the figure code reads, same file names) of the
%   ROI / decoder / BIC / residual / BMS / VIF results from DERIV/work.
cfg = repro_config();
out = fullfile(cfg.repo_dir, 'artifacts', 'neural');
if ~exist(out, 'dir'); mkdir(out); end
maps = {45, {'RU', 'TU'}; 29, {'DV'}; 67, {'RU'}; 68, {'TU'}; 69, {'V'}};
for i = 1:size(maps, 1)
    m = maps{i, 1};
    src = fullfile(cfg.model_dir, sprintf('model%d', m));
    dst = fullfile(out, 'glmOutput', sprintf('model%d', m));
    if ~exist(dst, 'dir'); mkdir(dst); end
    copyfile(fullfile(src, 'contrasts.mat'), dst);
    C = load(fullfile(src, 'contrasts.mat'));
    for c = maps{i, 2}
        k = find(strcmp(C.contrasts, c{1}));
        sd = fullfile(src, sprintf('con%d', k)); dd = fullfile(dst, sprintf('con%d', k));
        if ~exist(dd, 'dir'); mkdir(dd); end
        gzip(fullfile(sd, 'spmT_0001.nii'), dd);
        if exist(fullfile(sd, 'mask.nii'), 'file'); gzip(fullfile(sd, 'mask.nii'), dd); end
        S = load(fullfile(sd, 'SPM.mat'));  % keep SPM.mat as is (smoothness/RESELs for cluster FWE)
        SPM = S.SPM; save(fullfile(dd, 'SPM.mat'), 'SPM');
    end
end
w = cfg.work_dir;
keep = {
    'main_effect_*.mat',                         {}                                  % small: keep all
    'univariate_decoder_refactored_*.mat',       {'results_orig', 'results_both'}
    'univariate_decoder_both_badre_*.mat',       {'results_all', 'results_orig'}
    'univariate_decoder_residuals2_*.mat',       {'ts', 'ps', 'dfs', 'region', 'corr_zrs', 'corr_rs'}
    'cross_subj_*_bic_*.mat',                    {}
    'glm_bic_bms.mat',                           {'pxps', 'region', 'glms', 'bics'}
    'vifs.mat',                                  {}
    };
for i = 1:size(keep, 1)
    d = dir(fullfile(w, keep{i, 1}));
    for j = 1:numel(d)
        f = fullfile(d(j).folder, d(j).name);
        if isempty(keep{i, 2})
            copyfile(f, fullfile(out, d(j).name));
        else
            vars = intersect(keep{i, 2}, who('-file', f));
            S = load(f, vars{:}); %#ok<NASGU>
            if isfield(S, 'results_both') && iscell(S.results_both) && numel(S.results_both) > 2
                % show_figure('tab:augmented') reads only ROI #1 (RU) and #2 (TU) of each decoder file;
                % the other fitted GLME objects (several MB each) stay in tier B.
                S.results_both(3:end) = {[]};
            end
            save(fullfile(out, d(j).name), '-struct', 'S');
        end
        fprintf('tier A: %s\n', d(j).name);
    end
end
end
