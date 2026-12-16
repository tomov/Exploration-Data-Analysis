function EXPT = exploration_expt(local)

    % creates EXPT structure for CCNL fMRI processing pipeline
    %
    % USAGE: EXPT = contextExpt()
    %
    % INPUTS:
    %   local (optional) - true if file path is on local computer, false if on NCF
    %
    % OUTPUTS:
    %   EXPT - experiment structure with fields
    %          .TR - repetition time
    %          .create_multi - function handle for creating multi structure
    %          .modeldir - where to put model results
    %          .subject(i).datadir - directory for subject data
    %          .subject(i).functional - .nii files for runs
    %          .subject(i).structural - .nii for structural scan
    %
    % Cody Kommers, July 2016
    % Momchil Tomov, Nov 2016
    
    % [uep-repro PATCH P1] paths come from repro_config (env vars), not the
    % hard-coded /ncf/gershman/Lab/Exploration/ or Dropbox paths. Subject
    % directories are named after the BIDS subject (sub-XX) and are populated
    % from BIDS by pipeline/uep_stage_bids.m. Run selection (goodRuns) is
    % unchanged: run00k.nii == BIDS run-0k == original acquisition run k.
    %
    cfg = repro_config();
    exptdir = [cfg.deriv_dir, filesep];

    [allSubjects, subjdirs, goodRuns] = exploration_getSubjectsDirsAndRuns();

    for subj = 1:length(allSubjects)
        subjdir = fullfile(cfg.subjects_dir, sprintf('sub-%02d', subj));
        EXPT.subject(subj).datadir = fullfile(subjdir, 'preproc');

        EXPT.subject(subj).structural = 'struct.nii';

        i = 1;
        for run = 1:length(goodRuns{subj})
            if(goodRuns{subj}(run))
                EXPT.subject(subj).functional{i} = ['run',sprintf('%03d',run),'.nii'];
                i = i + 1;
            end
        end
    end

    % TR repetition time
    EXPT.TR = 2; %seconds

    % Function handle to create subject multi structure
    EXPT.create_multi = @exploration_create_multi;
    % Function handle to create subject RSA structure
    EXPT.create_rsa = @exploration_create_rsa;

    % Where you want model output da:ta to live
    EXPT.modeldir = cfg.model_dir;
    % Where the RSA output lives
    EXPT.rsadir = fullfile(cfg.deriv_dir, 'rsaOutput');
    
    % Where the data live, but not sure which data
    EXPT.datadir = fullfile(cfg.deriv_dir, 'testOutput');


end
