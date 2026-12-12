function ea_perform_lc(options)
% This function is the main execution function of LEAD-DBS Connectome.
% __________________________________________________________________________________
% Copyright (C) 2014 Charite University Medicine Berlin, Movement Disorders Unit
% Andreas Horn

% BIDS fix: Ensure options.prefs has correct BIDS paths
directory = [options.root, options.patientname, filesep];

% Always call ea_getptopts for BIDS datasets to ensure correct paths
if contains(directory, 'derivatives') || contains(directory, 'leaddbs')
    try
        options = ea_getptopts(directory, options);
    catch
        % If ea_getptopts fails, try to construct BIDS paths manually
        warning('Could not load BIDS paths via ea_getptopts, attempting manual path construction');
    end
end
% LC-only: correct anatomical anchor in-memory (do not change ea_getptopts)
options = ea_lc_resolve_anat_anchor(options);

%% structural parts
doStruc = options.lc.struc.ft.do || options.lc.struc.ft.normalize || options.lc.struc.compute_CM;
overwrite = isfield(options, 'overwriteapproved') && options.overwriteapproved;
dwiSessions = {};
if doStruc || options.lc.struc.compute_GM
    if contains(directory, 'derivatives') || contains(directory, 'leaddbs')
        options = ea_prepare_dti_bids(options);
        options = ea_lc_resolve_anat_anchor(options);
    end
    if isfield(options, 'subj') && isfield(options.subj, 'preproc') && ...
            isfield(options.subj.preproc, 'dwi') && isstruct(options.subj.preproc.dwi)
        dwiSessions = fieldnames(options.subj.preproc.dwi);
    end
end

if doStruc
    disp('*** Performing structural parts of LEAD-Connectome...');
    if isempty(dwiSessions)
        % Legacy / single-session fallback
        dwiSessionsLoop = {''};
    else
        dwiSessionsLoop = dwiSessions;
    end

    for ds = 1:numel(dwiSessionsLoop)
        sesKey = dwiSessionsLoop{ds};
        if ~isempty(sesKey)
            sesOpts = ea_setdwisession(options, sesKey);
            sesPrefix = options.subj.preproc.dwi.(sesKey).prefix;
            if numel(dwiSessionsLoop) > 1
                fprintf('\n--- Processing DWI session: %s ---\n', sesKey);
            end
        else
            sesOpts = options;
            sesPrefix = '';
        end

        ftrDwiPath  = fullfile(directory, sesOpts.prefs.FTR_unnormalized);
        ftrNormPath = fullfile(directory, sesOpts.prefs.FTR_normalized);

        % 1. Fiber tracking (skip completed session unless Overwrite)
        if sesOpts.lc.struc.ft.do
            if ~overwrite && isfile(ftrDwiPath)
                fprintf('Fiber tracking already exists, skipping: %s\n', ftrDwiPath);
            else
                ea_perform_ft_proxy(sesOpts);
            end
        end

        % 2. Normalize fibers (skip completed session unless Overwrite)
        if sesOpts.lc.struc.ft.normalize
            if ~overwrite && isfile(ftrNormPath)
                fprintf('Normalized fibers already exist, skipping: %s\n', ftrNormPath);
            else
                ea_normalize_fibers(sesOpts);
            end
        end

        % 3. Structural connectivity matrix
        if sesOpts.lc.struc.compute_CM
            if ~exist([options.root,options.patientname,filesep,'connectomics'],'dir')
                mkdir([options.root,options.patientname,filesep,'connectomics']);
            end
            expfolder=[options.root,options.patientname,filesep,'connectomics',filesep,options.lc.general.parcellation,filesep];
            if ~exist(expfolder,'dir')
                mkdir(expfolder);
            end
            if ~isempty(sesPrefix)
                cmBase = [sesPrefix, 'desc-dwi_CM'];
            else
                cmBase = 'DTI_CM';
            end
            cmMatPath = fullfile(expfolder, [cmBase, '.mat']);
            cmPngPath = fullfile(expfolder, [cmBase, '.png']);
            if ~isfile(cmMatPath) || overwrite
                if ~isfile(ftrDwiPath)
                    warning('Fibertracking has not been done yet. Will do so before estimating structural connectivity matrix.');
                    ea_perform_ft_proxy(sesOpts);
                end
                DTI_CM=ea_createCM_dti(sesOpts);
                cm=ea_export_CM_png(DTI_CM,'DWI Connectivity matrix',sesOpts,[0 mean(DTI_CM(:))+2*std(DTI_CM(:))]);
                save(cmMatPath,'DTI_CM','-v7.3');
                saveas(cm,cmPngPath);
            else
                fprintf('DWI connectivity matrix already exists, skipping: %s\n', cmMatPath);
            end
        end
    end
    disp('*** Done.');
end

%% functional parts
if options.lc.func.compute_GM || options.lc.func.compute_CM
    disp('*** Performing functional parts of LEAD-Connectome...');

    % Copy any missing rs-fMRI files from rawdata to preprocessing/func
    directory = [options.root, options.patientname, filesep];
    options = ea_prepare_fmri_bids(options);
    preprocFuncDir = fullfile(directory, 'preprocessing', 'func');

    boldFiles = [];
    if isfolder(preprocFuncDir)
        boldFiles = dir(fullfile(preprocFuncDir, '*_bold.nii'));
        boldFiles = boldFiles(~strncmp({boldFiles.name}, '._', 2));
        boldFiles = boldFiles(~startsWith({boldFiles.name}, {'mean', 'r', 'sr', 'hdmean'}));
    end
    
    % get files with rs-fMRI data
    % BIDS-aware: Build restfiles struct consistently
    if ~isempty(boldFiles)
        % Found BOLD files in preprocessing/func
        options.prefs.n_rest = numel(boldFiles);
        % Build restfiles struct with relative paths
        restfiles = struct('name', {}, 'folder', {});
        for i = 1:numel(boldFiles)
            % Store relative path from subject directory
            restfiles(i).name = strrep(fullfile(boldFiles(i).folder, boldFiles(i).name), directory, '');
            restfiles(i).folder = directory;
        end
    elseif isfield(options.prefs, 'rest') && ~isempty(options.prefs.rest) && contains(options.prefs.rest, filesep)
        % BIDS mode: rest is already set to a relative path
        restfiles = struct('name', options.prefs.rest, 'folder', directory);
        options.prefs.n_rest = 1;
    else
        % Classic mode: search for rest files using search string
        if ~isfield(options.prefs, 'rest_searchstring')
            options.prefs.rest_searchstring = 'rest*.nii';
        end
        restfilesRaw = dir([options.root,options.patientname,filesep,options.prefs.rest_searchstring]);
        options.prefs.n_rest = numel(restfilesRaw);
        % Convert to relative paths
        restfiles = struct('name', {}, 'folder', {});
        for i = 1:numel(restfilesRaw)
            restfiles(i).name = restfilesRaw(i).name;  % Classic mode: just filename
            restfiles(i).folder = directory;
        end
    end

    % display number of rs-fMRI files to analyze
    disp(['*** ' num2str(options.prefs.n_rest) ' rs-fMRI files to analyze...']);
end

% connectivity matrix steps:
if options.lc.func.compute_CM
    if ~exist([options.root,options.patientname,filesep,'connectomics'],'dir')
        mkdir([options.root,options.patientname,filesep,'connectomics']);
    end
    % set export folder and check if it exists
    expfolder=[options.root,options.patientname,filesep,'connectomics',filesep,options.lc.general.parcellation,filesep];
    if ~exist(expfolder,'dir')
        mkdir(expfolder);
    end
    [~, presentfiles] = ea_assignpretra(options);
    % set filenames for each rs-fMRI file
    for irest = 1:options.prefs.n_rest
        % set filenames for this iteration
        options.prefs.rest = restfiles(irest).name;
        
        % BIDS FIX: Use ea_prependFilename to preserve paths
        options.prefs.pprest = ea_prependFilename(options.prefs.rest, 'sr'); % preprocessed rs-fMRI data
        options.prefs.glrest = ea_prependFilename(options.prefs.rest, 'glr'); % preprocessed and normalized rs-fMRI data
        
        % Get just the basename for the timecourse filename
        [~,name,ext] = fileparts(restfiles(irest).name);
        options.prefs.gmtc=strcat(name,'_tc.mat'); % extracted timecourses of resting state fMRI data

        % create connectivity matrix for each rs-fMRI file
        % BIDS FIX: Use simple file check instead of ea_reglocked
        cmFile = [expfolder,ea_stripext(options.prefs.rest),'_fMRI_CM.mat'];
        if ~exist(cmFile, 'file')
            disp(['Creating connectivity matrix for rs-fMRI file #',num2str(irest),': ',options.prefs.rest]);
            [fMRI_CM, gmtc]=ea_createCM_fmri(options);
            cm=ea_export_CM_png(fMRI_CM,['fMRI Connectivity matrix for ',name],options);
            save([expfolder,options.prefs.gmtc],'gmtc');
            save([expfolder,name,'_fMRI_CM.mat'],'fMRI_CM','-v7.3');
            saveas(cm,[expfolder,name,'_fMRI_CM.png']);
        else
            disp(['Connectivity matrix already exists for: ',options.prefs.rest]);
        end % end loop for this rs-fMRI file
    end % end loop for for all rs-fMRI files
end % end connectivity matrix section

if options.lc.func.compute_GM || options.lc.func.compute_CM
    disp(['*** Done analyzing ' num2str(options.prefs.n_rest) ' rs-fMRI files...']);
end

% graph metrics section below:
% for multiple file support: need to edit `ea_computeGM`
if options.lc.func.compute_GM || options.lc.struc.compute_GM % perform graph metrics
    if ~exist([options.root,options.patientname,filesep,'connectomics'],'dir')
        mkdir([options.root,options.patientname,filesep,'connectomics']);
    end
    expfolder=[options.root,options.patientname,filesep,'connectomics',filesep,options.lc.general.parcellation,filesep];
    if ~exist(expfolder,'dir')
        mkdir(expfolder);
    end

    modes=cell(0);
    finas=cell(0);
    threshs=cell(0);
    fs=[]; % functional/structural measure (for structure-function similarity)
    if options.lc.func.compute_GM
        for irest = 1:options.prefs.n_rest
            modes{end+1}='fMRI';
            [~,rbase]=fileparts(restfiles(irest).name);
            finas{end+1}=[rbase,'_fMRI'];
            threshs{end+1}=options.lc.graph.fthresh;
            fs(end+1)=1;
        end
    end

    if options.lc.struc.compute_GM
        if ~isempty(dwiSessions)
            for ds = 1:numel(dwiSessions)
                sesPrefix = options.subj.preproc.dwi.(dwiSessions{ds}).prefix;
                modes{end+1}='DTI';
                finas{end+1}=[sesPrefix, 'desc-dwi'];
                threshs{end+1}=options.lc.graph.sthresh;
                fs(end+1)=2;
            end
        else
            modes{end+1}='DTI';
            finas{end+1}='DTI';
            threshs{end+1}=options.lc.graph.sthresh;
            fs(end+1)=2;
        end
    end

    % Ensure required CM files exist before graph metrics
    missing = {};
    for mode = 1:length(modes)
        cmPath = [expfolder, finas{mode}, '_CM.mat'];
        if ~exist(cmPath, 'file')
            missing{end+1} = cmPath;
        end
    end
    if options.lc.graph.struc_func_sim
        dtiCmHits = [dir(fullfile(expfolder, '*_desc-dwi_CM.mat')); dir(fullfile(expfolder, 'DTI_CM.mat'))];
        if isempty(dtiCmHits)
            missing{end+1} = fullfile(expfolder, '*_desc-dwi_CM.mat');
        end
    end
    if ~isempty(missing)
        ea_error(['Connectivity matrix file(s) not found. Enable "Compute connectivity matrix" for the relevant modality (structural and/or functional) and run again.\nMissing: ', strjoin(missing, '\n       ')]);
    end

    try
        ea_computeGM(options,modes,finas,threshs,fs);
    catch ME
        if contains(ME.message, 'Unable to read')
            ea_error('Connectivity matrix file(s) not found or unreadable. Enable "Compute connectivity matrix" (structural and/or functional) and run again.\nOriginal: %s', ME.message);
        end
        rethrow(ME);
    end
end

disp('*** Done.');
