function uep_neural(analysis, varargin)
% UEP_NEURAL  ROI / decoding / BIC / residual analyses = the ORIGINAL calls listed in UEP_FIGURE_MAP.md,
% run with cwd = <DERIV_DIR>/work (all outputs are written there under their original names).
%
% Needs the group-level contrasts of GLM 45 and 29 (repro('con',45), repro('con',29)) and the
% first levels of all 31 subjects. Typical runtimes (31 subjects, 1 core):
%
%   'masks'          Badre/DLPFC 10-mm sphere ROIs  (seconds)                        -> work/masks/*.nii
%   'main_effect'    ROI betas, Fig 3b/4b (4 calls, ~30 min each)                     -> main_effect_*.mat
%   'decoder', k     Table 1 decoders, k = 1..6 (2-5 h each; see list below)          -> univariate_decoder_*.mat
%   'bic'            Fig 5b,c cross-subject BIC correlations (~10 min)                -> cross_subj_*_bic_*.mat
%   'residuals'      residual variance vs TU^2 in left M1 (~4 h)                       -> univariate_decoder_residuals2_*.mat
%   'glm2a_bms'      GLM 29 vs 71 vs 72 BMS in the |DV| ROI (minutes; needs GLMs 71, 72) -> glm_bic_bms.mat
%   'vifs'           VIFs of GLM 36 designs (needs repro('glm_design',36,s) for all s)  -> vifs.mat
%   'all'            everything above in order (decoders sequentially: ~20 h)
%
% decoder k:  1 RLPFC RU   2 RLPFC TU   3 DLPFC RU   4 DLPFC TU   5 RLPFC RU + DLPFC TU (both)   6 left-M1 DV ROIs

cfg = repro_config();
work = uep_prepare_work();
cdir = pwd; c = onCleanup(@() cd(cdir));
cd(work);
t0 = tic;
switch analysis
    case 'masks'
        badre_2012_create_masks(true, 10);
        dlpfc_2012_create_masks(true, 10);
    case 'main_effect'
        ensure_masks();
        main_effect(-1, 'badre', 45, 'RU', false, 100, 1);
        main_effect(-1, 'badre', 45, 'TU', false, 100, 1);
        main_effect(-1, 'dlpfc', 45, 'RU', false, 100, 1);
        main_effect(-1, 'dlpfc', 45, 'TU', false, 100, 1);
    case 'decoder'
        ensure_masks();
        k = varargin{1};
        switch k
            case 1, univariate_decoder_refactored(-1, 'badre', 45, 'RU', false, 1, 2, true, false, 100, 1, true, true, false, false);
            case 2, univariate_decoder_refactored(-1, 'badre', 45, 'TU', false, 1, 2, true, false, 100, 1, true, true, false, false);
            case 3, univariate_decoder_refactored(-1, 'dlpfc', 45, 'RU', false, 1, 2, true, false, 100, 1, true, true, false, false);
            case 4, univariate_decoder_refactored(-1, 'dlpfc', 45, 'TU', false, 1, 2, true, false, 100, 1, true, true, false, false);
            case 5, univariate_decoder_both_badre(45, 1, 2, false, 1, 2, true, false, 100, 1, true, true);
            case 6, univariate_decoder_refactored(29, 'DV', 29, 'DV', false, 1, 2, true, false, 100, 1, true, true, false, false);
            otherwise, error('repro:neural', 'decoder index must be 1..6');
        end
    case 'bic'
        cross_subj_perf_bic(29, 'DV', 29, 0, false, 100, false, false);
        cross_subj_lik_bic(29, 'DV', 29, 0, false, 100, false, false);
        % the current code appends _contra=0; show_figure('fig:DV') loads the older name without it
        for w = {'perf', 'lik'}
            src = sprintf('cross_subj_%s_bic_roiglm29_DV_glm29_sphere_standardize=0_corr=0_extent=100_contra=0.mat', w{1});
            dst = strrep(src, '_contra=0', '');
            copyfile(src, dst);
        end
    case 'residuals'
        univariate_decoder_residuals2(29, 'DV', 29, 'DV', false, 1, 2, true, false, 100, 1, true, true, false, false);
    case 'glm2a_bms'
        run_script('glm_bic_bms');
    case 'vifs'
        EXPT = exploration_expt();
        [vifs, names] = ccnl_vifs(EXPT, 36); %#ok<ASGLU>
        save('vifs.mat', 'vifs', 'names');
    case 'all'
        for a = {'masks', 'main_effect', 'bic'}; uep_neural(a{1}); end
        for k = 1:6; uep_neural('decoder', k); end
        uep_neural('residuals');
    otherwise
        error('repro:neural', 'unknown analysis "%s"', analysis);
end
fprintf('[uep_neural] %s done in %.1f min (outputs in %s)\n', analysis, toc(t0)/60, work);
end

function ensure_masks()
if ~exist(fullfile('masks', 'badre_rlpfc_36_56_-8_r=10.0mm.nii'), 'file') || ...
        ~exist(fullfile('masks', 'badre_dlpfc_38_30_34_r=10.0mm.nii'), 'file')
    badre_2012_create_masks(true, 10);
    dlpfc_2012_create_masks(true, 10);
end
end

function run_script(name)
eval(name);  % original is a script beginning with "clear all"
end
