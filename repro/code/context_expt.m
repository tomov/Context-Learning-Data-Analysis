function EXPT = context_expt(local)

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
    
    % set default parameters
    %
    if nargin < 1
        [~, name] = system('hostname');
        if ~isempty(strfind(name, 'omchil'))
            % err on the side of falsely thinking it's NCF. Because locally
            % you will catch that mistake immediatley. On NCF, you will
            % catch it after you're already sent 100 jobs and they all
            % fail 2 days later...
            %
            local = true;
        else
            local = false;
        end
    end
    
    % set main directory
    %
    % [repro patch] paths come from repro_config.m (environment variables) instead of the
    % hard-coded Dropbox / NCF paths ('/Users/momchil/Dropbox/research/context/', '/ncf/gershman/Lab/ConLearn/')
    cfg = repro_config();
    
    % Load data from file with all subjects
    %
    [data, metadata] = load_data(fullfile('data', 'fmri.csv'), true, getGoodSubjects());
    
    [allSubjects, subjdirs, nRuns] = context_getSubjectsDirsAndRuns();
    allSubjects
    metadata.allSubjects
    assert(isequal(allSubjects, metadata.allSubjects));
    
    for subj = 1:length(allSubjects)
        EXPT.subject(subj).datadir = fullfile(cfg.preproc_dir, subjdirs{subj}); % [repro patch] was <exptdir>/subjects/<CBS dir>/preproc
        
        EXPT.subject(subj).structural = 'struct.nii';
        
        assert(nRuns{subj} == length(unique(data.runId(strcmp(data.participant, allSubjects{subj})))));
        for run = 1:nRuns{subj}
            EXPT.subject(subj).functional{run} = ['run',sprintf('%03d',run),'.nii'];
        end
        disp(EXPT.subject(subj));
    end
    
    % TR repetition time
    EXPT.TR = 2; %seconds
    % Function handle to create subject multi structure
    EXPT.create_multi = @context_create_multi;
    EXPT.create_rsa = @context_create_rsa;
    % Where you want model output data to live
    EXPT.modeldir = cfg.glm_dir; % [repro patch] was <exptdir>/glmOutput
    EXPT.rsadir = fullfile(cfg.deriv_dir, 'rsaOutput'); % [repro patch]
    
    % Where the data live, but not sure which data
    EXPT.datadir = fullfile(cfg.deriv_dir, 'testOutput'); % [repro patch]


end
