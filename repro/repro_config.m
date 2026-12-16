function cfg = repro_config()
% REPRO_CONFIG  All paths/settings for the UEP reproduction, from environment variables.
%
%   BIDS_DIR      raw BIDS dataset root (OpenNeuro download)          [default: the enclosing dataset, see below]
%   UEP_TIERB_DIR tier-B derivative (first-level contrasts, full .mat results) [default: <dataset>/derivatives/uep-repro]
%   DERIV_DIR     where all outputs go (preproc, glmOutput, results)   [default: <repo>/derivatives, or ~/uep-repro-out inside a dataset]
%   ARTIFACT_DIR  cached intermediates shipped with the repo           [default: <repo>/artifacts]
%   SPM_DIR       SPM12 r6906 directory                                [default: <repo>/external/spm12]
%   FIG_DIR       figure output dir                                    [default: <repo>/figures, or DERIV_DIR/figures inside a dataset]
%   NCPU          max computational threads (0 = MATLAB default)       [default: 0]
%   UEP_BEHAV_SOURCE  'auto' | 'bids' | 'repo'  where data.csv comes from (see README)  [default: auto]
%   UEP_USE_CACHE  1 = seed work/ with cached intermediates from ARTIFACT_DIR (default); 0 = recompute
%   UEP_KEEP_INTERMEDIATE  1 = keep run*.nii / u* / wu* after preprocessing          [default: 0]
%
% In the compiled (Docker) version the repo files live inside the CTF archive;
% REPO_DIR then defaults to /opt/uep-repro (set by the Dockerfile) and can be overridden.

cfg.repo_dir = getenv_default('REPO_DIR', '');
if isempty(cfg.repo_dir)
    if isdeployed
        cfg.repo_dir = '/opt/uep-repro';
    else
        cfg.repo_dir = fileparts(mfilename('fullpath'));
    end
end
% Inside the OpenNeuro dataset (<dataset>/code/uep-repro, not compiled), the defaults point at the
% dataset itself: BIDS_DIR = <dataset> (if its dataset_description.json says DatasetType raw), tier B =
% <dataset>/derivatives/uep-repro, and outputs go OUTSIDE the dataset, to ~/uep-repro-out.
% The compiled binary/container is unaffected (it always gets its paths from the Dockerfile env vars).
cfg.dataset_dir = '';
if ~isdeployed
    ds = fileparts(fileparts(cfg.repo_dir));
    if is_raw_bids(ds); cfg.dataset_dir = ds; end
end
if isempty(cfg.dataset_dir)
    def_deriv = fullfile(cfg.repo_dir, 'derivatives'); def_tierb = '';
else
    home = getenv('HOME'); if isempty(home); home = getenv('USERPROFILE'); end
    if isempty(home); home = tempdir; end
    def_deriv = fullfile(home, 'uep-repro-out');
    def_tierb = fullfile(cfg.dataset_dir, 'derivatives', 'uep-repro');
    if ~exist(def_tierb, 'dir'); def_tierb = ''; end
end
cfg.bids_dir     = getenv_default('BIDS_DIR', cfg.dataset_dir);
cfg.deriv_dir    = getenv_default('DERIV_DIR', def_deriv);
cfg.tierb_dir    = getenv_default('UEP_TIERB_DIR', def_tierb);
cfg.artifact_dir = getenv_default('ARTIFACT_DIR', fullfile(cfg.repo_dir, 'artifacts'));
cfg.spm_dir      = getenv_default('SPM_DIR', fullfile(cfg.repo_dir, 'external', 'spm12'));
if isempty(cfg.dataset_dir)
    cfg.fig_dir  = getenv_default('FIG_DIR', fullfile(cfg.repo_dir, 'figures'));
else
    cfg.fig_dir  = getenv_default('FIG_DIR', fullfile(cfg.deriv_dir, 'figures'));
end
cfg.expected_dir = fullfile(cfg.repo_dir, 'expected');
cfg.code_dir     = fullfile(cfg.repo_dir, 'code');
cfg.ncpu         = str2double(getenv_default('NCPU', '0'));
cfg.behav_source = getenv_default('UEP_BEHAV_SOURCE', 'auto');
cfg.use_cache    = str2double(getenv_default('UEP_USE_CACHE', '1')) == 1;
cfg.keep_intermediate = str2double(getenv_default('UEP_KEEP_INTERMEDIATE', '0')) == 1;

% derived locations (mirror the original /ncf/gershman/Lab/Exploration/ layout)
cfg.subjects_dir = fullfile(cfg.deriv_dir, 'subjects');   % subjects/sub-XX/preproc/{struct.nii,run00k.nii,...}
cfg.model_dir    = fullfile(cfg.deriv_dir, 'glmOutput');  % glmOutput/model<g>/subj<s>, con<k>
cfg.work_dir     = fullfile(cfg.deriv_dir, 'work');       % cwd for the original analysis code (relative loads/saves)
cfg.nsubjects    = 31;
end

function v = getenv_default(name, def)
v = getenv(name);
if isempty(v); v = def; end
end

function tf = is_raw_bids(ds)
% true if ds/dataset_description.json exists and its DatasetType is "raw" (the BIDS default if absent)
tf = false;
f = fullfile(ds, 'dataset_description.json');
if ~exist(f, 'file'); return; end
try
    j = jsondecode(fileread(f));
    tf = ~isfield(j, 'DatasetType') || strcmpi(j.DatasetType, 'raw');
catch
    tf = false;
end
end
