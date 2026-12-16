function repro(stage, varargin)
% REPRO  Single entry point for the UEP reproduction (interactive MATLAB and compiled binary).
%
% Tomov, Truong, Hundia & Gershman (2020) Nat Commun 11:2371.
% All arguments may be given as strings (compiled binary / command line) or numbers.
%
%  Data preparation
%   repro('datacsv')                 build <work>/data.csv from BIDS events (UEP_BEHAV_SOURCE=auto|bids|repo)
%   repro('verify_bids', subj)       compare BIDS route vs authors' data.csv + GLM multi structs (default subj 1)
%   repro('stage', subj)             gunzip BIDS T1w/BOLD into the ccnl-fmri layout
%  fMRI
%   repro('preprocess', subj)        stage + original ccnl_fmri_preproc (SPM12)       ~5-8 h / subject
%   repro('glm', model, subj)        first-level GLM (paper GLM1 = 45, GLM2 = 29, GLM2A = 71; S9 = 67,68,69)
%   repro('glm_design', model, subj) design matrix only (SPM.mat; used for the GLM 36 VIF figure)
%   repro('con', model)              contrasts + group one-sample t (all 31 subjects; needs every first level)
%   repro('con_group', model)        group one-sample t only, from existing first-level con_*.nii (tier B)
%   repro('neural', analysis)        ROI / decoding / BIC / residual analyses (see pipeline/uep_neural.m)
%  Behavior / simulations
%   repro('behavior', analysis)      behavioral fits & simulations (see pipeline/uep_behavior.m)
%  Figures
%   repro('figure', name)            e.g. 'fig2', 'fig3', 'S1' (see pipeline/uep_figure.m)
%   repro('all_figures')             every figure whose inputs exist
%   repro('check')                   compare figures/*.json against expected/ (writes figures/check_report.tsv)
%   repro('info')                    print configuration
%   repro('selftest', subj)          ~10 min check of SPM/Stats pieces in this MATLAB/runtime
%
% Paths: see repro_config.m (BIDS_DIR, DERIV_DIR, ARTIFACT_DIR, SPM_DIR, FIG_DIR, NCPU).

% functions reached only through feval/load (for the MATLAB Compiler):
%#function fitglme GeneralizedLinearMixedModel LinearMixedModel immse
%#function fig_pxp fig2_text_stats fig_neural_RU fig_neural_TU fig_neural_DV fig_neural_corr fig_neural_1reg tab_augmented
%#function tab_clusters_RU tab_clusters_TU tab_clusters_DV fig_residuals fig_glm2a_bms
%#function simulate recovery_gen exploration_create_multi exploration_create_rsa
if nargin < 1; stage = 'info'; end
args = cellfun(@num_if_possible, varargin, 'UniformOutput', false);
cfg = setup_paths();
fprintf('[repro] stage=%s args=%s  (MATLAB %s, deployed=%d)\n', stage, ...
    strjoin(cellfun(@tostr, varargin, 'UniformOutput', false), ' '), version, isdeployed);

switch lower(stage)
    case 'info'
        disp(cfg);
        if exist('spm', 'file'); fprintf('SPM: %s\n', spm('Ver')); end
    case 'datacsv'
        uep_prepare_work();
        out = fullfile(cfg.work_dir, 'data.csv');
        if exist(out, 'file'); delete(out); end
        uep_make_datacsv(out, getarg(args, 1, ''));
    case 'verify_bids'
        uep_verify_bids(getarg(args, 1, 1));
    case 'selftest'
        uep_selftest(getarg(args, 1, 1));
    case 'stage'
        uep_stage_bids(subj_num(args{1}), getarg(args, 2, false));
    case 'preprocess'
        uep_preprocess(subj_num(args{1}));
    case 'glm'
        uep_glm(args{1}, subj_num(args{2}));
    case 'glm_design'
        uep_glm(args{1}, subj_num(args{2}), true);
    case {'con', 'group'}
        uep_con(args{1}, getarg(args, 2, []));
    case 'con_group'
        uep_con_group(args{1}, getarg(args, 2, []));
    case 'neural'
        uep_neural(args{:});
    case 'behavior'
        uep_behavior(args{:});
    case 'figure'
        uep_figure(args{:});
    case 'all_figures'
        uep_figure('all');
    case 'tier_a'
        uep_make_tierA();
    case 'compare_routes'
        uep_compare_routes(args{:});
    case 'check'
        uep_check();
    otherwise
        error('repro:stage', 'Unknown stage "%s". See help repro.', stage);
end
end

function v = num_if_possible(x)
v = x;
if ischar(x) || isstring(x)
    d = str2double(x);
    if ~isnan(d) && ~any(isletter(char(x)))
        v = d;
    elseif any(strcmpi(x, {'true', 'false'}))
        v = strcmpi(x, 'true');
    end
end
end

function s = tostr(x)
if ischar(x); s = x; else; s = mat2str(x); end
end

function v = getarg(args, i, def)
if numel(args) >= i; v = args{i}; else; v = def; end
end

function s = subj_num(x)
if ischar(x); x = str2double(regexprep(x, '^sub-', '')); end
s = x;
end
