function cfg = setup_paths(spm_dir)
% SETUP_PATHS  Put the reproduction code, vendored deps and SPM12 on the MATLAB path.
%
%   cfg = setup_paths()            % SPM from $SPM_DIR or <repo>/external/spm12
%   cfg = setup_paths('/my/spm12') % explicit SPM12 (r6906 recommended; see README)
%
% Path order matters a little: the original code (code/) goes on top, as it did
% when the authors ran everything with the repo as working directory.
% In a compiled (deployed) binary the path is fixed at compile time, so this
% only creates directories / sets threads.

if nargin >= 1 && ~isempty(spm_dir)
    setenv('SPM_DIR', spm_dir);
end
cfg = repro_config();

if ~isdeployed
    root = cfg.repo_dir;
    if ~exist(fullfile(cfg.spm_dir, 'spm.m'), 'file')
        error('repro:nospm', ['SPM12 not found at %s. Run ./get_deps.sh, or set SPM_DIR, ', ...
            'or call setup_paths(''/path/to/spm12'').'], cfg.spm_dir);
    end
    addpath(cfg.spm_dir);
    addpath(fullfile(cfg.spm_dir, 'config'));
    addpath(fullfile(cfg.spm_dir, 'matlabbatch'));
    addpath(fullfile(root, 'external', 'helper'));
    addpath(fullfile(root, 'external', 'mfit'));
    addpath(fullfile(root, 'external', 'ccnl-fmri'));
    addpath(fullfile(root, 'external', 'misc'));
    addpath(fullfile(root, 'pipeline'));
    addpath(fullfile(root, 'figures_code'));
    addpath(fullfile(root, 'code'));   % on top (mirrors cwd = original repo)
    addpath(root);
end

if cfg.ncpu > 0
    maxNumCompThreads(cfg.ncpu);
end
end
