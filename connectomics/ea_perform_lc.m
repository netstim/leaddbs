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
funcKeys = {};
restfiles = struct('name', {}, 'folder', {});
if options.lc.func.compute_GM || options.lc.func.compute_CM
    disp('*** Performing functional parts of LEAD-Connectome...');

    directory = [options.root, options.patientname, filesep];
    if contains(directory, 'derivatives') || contains(directory, 'leaddbs')
        options = ea_prepare_fmri_bids(options);
        options = ea_lc_resolve_anat_anchor(options);
    end

    if isfield(options, 'subj') && isfield(options.subj, 'preproc') && ...
            isfield(options.subj.preproc, 'func') && isstruct(options.subj.preproc.func)
        funcKeys = fieldnames(options.subj.preproc.func);
    end

    if ~isempty(funcKeys)
        options.prefs.n_rest = numel(funcKeys);
    else
        % Classic mode fallback: search for rest files using search string
        if ~isfield(options.prefs, 'rest_searchstring')
            options.prefs.rest_searchstring = 'rest*.nii';
        end
        restfilesRaw = dir([options.root,options.patientname,filesep,options.prefs.rest_searchstring]);
        options.prefs.n_rest = numel(restfilesRaw);
        for i = 1:numel(restfilesRaw)
            restfiles(i).name = restfilesRaw(i).name;
            restfiles(i).folder = directory;
        end
    end

    disp(['*** ' num2str(options.prefs.n_rest) ' rs-fMRI files to analyze...']);
end

% connectivity matrix steps:
if options.lc.func.compute_CM
    if ~exist([options.root,options.patientname,filesep,'connectomics'],'dir')
        mkdir([options.root,options.patientname,filesep,'connectomics']);
    end
    expfolder=[options.root,options.patientname,filesep,'connectomics',filesep,options.lc.general.parcellation,filesep];
    if ~exist(expfolder,'dir')
        mkdir(expfolder);
    end

    for irest = 1:options.prefs.n_rest
        if ~isempty(funcKeys)
            fKey = funcKeys{irest};
            funcOpts = ea_setfmrisession(options, fKey);
            funcPrefix = options.subj.preproc.func.(fKey).prefix;
            cmBase = [funcPrefix, 'desc-fmri_CM'];
            cmTitle = ['fMRI Connectivity matrix (', fKey, ')'];
        else
            funcOpts = options;
            funcOpts.prefs.rest = restfiles(irest).name;
            funcOpts.prefs.pprest = ea_prependFilename(funcOpts.prefs.rest, 'sr');
            funcOpts.prefs.glrest = ea_prependFilename(funcOpts.prefs.rest, 'glr');
            [~, name] = fileparts(restfiles(irest).name);
            funcOpts.prefs.gmtc = strcat(name, '_tc.mat');
            cmBase = [name, '_fMRI_CM'];
            cmTitle = ['fMRI Connectivity matrix for ', name];
        end

        cmMatPath = fullfile(expfolder, [cmBase, '.mat']);
        cmPngPath = fullfile(expfolder, [cmBase, '.png']);
        tcMatPath = fullfile(expfolder, funcOpts.prefs.gmtc);

        if ~isfile(cmMatPath) || overwrite
            disp(['Creating connectivity matrix for rs-fMRI file #',num2str(irest),': ',funcOpts.prefs.rest]);
            [fMRI_CM, gmtc] = ea_createCM_fmri(funcOpts);
            cm = ea_export_CM_png(fMRI_CM, cmTitle, funcOpts);
            save(tcMatPath, 'gmtc');
            save(cmMatPath, 'fMRI_CM', '-v7.3');
            saveas(cm, cmPngPath);
        else
            disp(['Connectivity matrix already exists, skipping: ', cmMatPath]);
        end
    end
end

if options.lc.func.compute_GM || options.lc.func.compute_CM
    disp(['*** Done analyzing ' num2str(options.prefs.n_rest) ' rs-fMRI files...']);
end

% graph metrics section below:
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
        if ~isempty(funcKeys)
            for irest = 1:numel(funcKeys)
                funcPrefix = options.subj.preproc.func.(funcKeys{irest}).prefix;
                modes{end+1}='fMRI';
                finas{end+1}=[funcPrefix, 'desc-fmri'];
                threshs{end+1}=options.lc.graph.fthresh;
                fs(end+1)=1;
            end
        else
            for irest = 1:options.prefs.n_rest
                modes{end+1}='fMRI';
                [~,rbase]=fileparts(restfiles(irest).name);
                finas{end+1}=[rbase,'_fMRI'];
                threshs{end+1}=options.lc.graph.fthresh;
                fs(end+1)=1;
            end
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
