function ea_autocoord(options)
% This function is the main function of LEAD-DBS. It will generate a
% vector of coordinates.
% Trajectory{1} will be the right trajectory, trajectory{2} the
% left one.
% For each hemisphere of the brain, this function will call the
% reconstruction routine ea_autocoord_side and lateron call functions for
% manual correction of the results, render and slice views.
% __________________________________________________________________________________
% Copyright (C) 2014 Charite University Medicine Berlin, Movement Disorders Unit
% Andreas Horn
options.tic=tic;

% set patientdir
options.prefs.patientdir = options.patientname;

% Get BIDS fetcher and subj struct
if isfield(options, 'leadfigure')
    bids = getappdata(options.leadfigure, 'bids');
    subjId = getappdata(options.leadfigure, 'subjId');
    if ~isempty(bids)
        options.bids = bids;
        if ~isempty(subjId{options.subjInd})
            options.subj = bids.getSubj(subjId{options.subjInd}, options.modality);
        end
    end
else % Exported code
    if ~isempty(options.uipatdirs{options.subjInd})
        datasetDir = regexp(options.uipatdirs{options.subjInd}, ['.*(?=\' filesep 'derivatives\' filesep 'leaddbs\' filesep 'sub-)'], 'match', 'once');

        % BIDS FIX: Only initialize BIDSFetcher if dataset root exists
        if ~isempty(datasetDir) && isfolder(datasetDir)
            try
                bids = BIDSFetcher(datasetDir);
                options.bids = bids;

                subjId = erase(options.uipatdirs, fullfile(datasetDir, 'derivatives', 'leaddbs', 'sub-'));
                if isfield(options, 'modality')
                    options.subj = bids.getSubj(subjId{options.subjInd}, options.modality);
                else
                    options.subj = bids.getSubj(subjId{options.subjInd});
                end
            catch ME
                ea_cprintf('CmdWinWarnings', 'BIDSFetcher initialization failed:\n%s\nContinuing with direct file access.\n', ME.message);
                % For Lead-Connectome, we use ea_getptopts instead
            end
        else
            % No valid BIDS dataset root found - use direct file access (Lead-Connectome mode)
            ea_cprintf('Comments', 'BIDSFetcher skipped - using direct file access for Lead-Connectome.\n');
        end
    end
end

if strcmp(options.leadprod, 'dbs')
    if options.importdcm.do && bids.subjDataOverview.hasSourcedata(options.subj.subjId)
        niftis = ea_dcm_to_nii(options.subj.sourcedataDir, fullfile(options.subj.rawdataDir, 'unsorted'), options.importdcm.tool);
        if isempty(niftis)
            ea_cprintf('CmdWinWarnings', 'No output found from DICOM to NIfTI conversion for "%s"!\n', options.subj.subjId);
            options.leadfigure.focus;
            return;
        end
    end

    if options.importdcm.do || options.importnii.do
        unsortedFiles = ea_regexpdir(fullfile(options.subj.rawdataDir, 'unsorted'), '.*\.nii(\.gz)?');
        if ~isempty(unsortedFiles)
            [~, returnCode] = ea_nifti_to_bids(unsortedFiles, bids.datasetDir, ['sub-', options.subj.subjId]);
            if ismember(returnCode, {'okay', 'discard', 'empty'})
                ea_delete(fullfile(options.subj.rawdataDir, 'unsorted'));
            end
            if ismember(returnCode, {'discard', 'empty'})
                rawEntries = dir(options.subj.rawdataDir);
                rawEntries = rawEntries(~ismember({rawEntries.name}, {'.', '..', '.DS_Store'}));
                sourceEntries = [];
                if isfolder(options.subj.sourcedataDir)
                    sourceEntries = dir(options.subj.sourcedataDir);
                    sourceEntries = sourceEntries(~ismember({sourceEntries.name}, {'.', '..', '.DS_Store'}));
                end
                if isempty(rawEntries) && isempty(sourceEntries)
                    ea_delete({options.subj.rawdataDir; options.subj.subjDir; options.subj.sourcedataDir});
                    if isfield(options, 'leadfigure') && ~isempty(options.leadfigure)
                        curUipatdir = getappdata(options.leadfigure, 'uipatdir');
                        if iscell(curUipatdir)
                            curUipatdir = curUipatdir(~strcmp(strip(curUipatdir, 'right', filesep), strip(options.subj.subjDir, 'right', filesep)));
                        else
                            curUipatdir = {};
                        end
                        if isempty(curUipatdir)
                            curUipatdir = {bids.datasetDir};
                        end
                        setappdata(options.leadfigure, 'uipatdir', curUipatdir);
                    end
                end
            end
        else
            ea_cprintf('CmdWinWarnings', 'No unsorted raw images found for "%s"!\n', options.subj.subjId);
        end

        options.leadfigure.focus;
        return;
    end
end

% get accurate electrode specifications and save it in options.
options = ea_resolve_elspec(options);

% check connectome-mapper tags
if strcmp(options.leadprod, 'mapper')
    ea_lcm(options);
end

if strcmp(options.leadprod, 'predict')
    ea_predict(options);
end

% only 3D-rendering viewer can be opened if no patient is selected.
if ~strcmp(options.patientname,'No Patient Selected') && ~isempty(options.patientname)
    % BIDS FIX: Check if options.bids exists (Lead-DBS mode)
    if ~isfield(options, 'bids')
        % Lead-Connectome mode: no miniset
        isMiniset = 0;
    else
        if isfile(fullfile(options.bids.datasetDir, 'miniset.json'))
            isMiniset = 1;
        else
            isMiniset = 0;
        end
    end

    % Copy post-op images to preprocessing folder, no preproc is done for now
    if  isMiniset || ~isfield(options, 'subj') || ~isfield(options.subj, 'postopAnat')
        fields = {};
    else
        fields = fieldnames(options.subj.postopAnat);
    end

    for i=1:length(fields)
        if ~isfile(options.subj.postopAnat.(fields{i}).preproc)
            ea_mkdir(fileparts(options.subj.postopAnat.(fields{i}).preproc));
            % Copy file to preproc, take care of .nii.gz raw image
            if strcmp(options.prefs.niiFileExt, '.nii')
                copyfile(options.subj.postopAnat.(fields{i}).raw, [options.subj.postopAnat.(fields{i}).preproc, '.gz']);
                gunzip([options.subj.postopAnat.(fields{i}).preproc, '.gz']);
                delete([options.subj.postopAnat.(fields{i}).preproc, '.gz']);
            else
                copyfile(options.subj.postopAnat.(fields{i}).raw, options.subj.postopAnat.(fields{i}).preproc);
            end
        end
    end

    % Preprocessing pre-op images
    preprocessing = 0;
    if isMiniset || ~isfield(options, 'subj') || ~isfield(options.subj, 'preopAnat')
        fields = {};
    else
        fields = fieldnames(options.subj.preopAnat);
    end

    for i=1:length(fields)
        if ~isfile(options.subj.preopAnat.(fields{i}).preproc)
            % Copy files
            ea_mkdir(fileparts(options.subj.preopAnat.(fields{i}).preproc));

            % Copy file to preproc, take care of .nii.gz raw image
            if strcmp(options.prefs.niiFileExt, '.nii')
                copyfile(options.subj.preopAnat.(fields{i}).raw, [options.subj.preopAnat.(fields{i}).preproc, '.gz']);
                gunzip([options.subj.preopAnat.(fields{i}).preproc, '.gz']);
                delete([options.subj.preopAnat.(fields{i}).preproc, '.gz']);
            else
                copyfile(options.subj.preopAnat.(fields{i}).raw, options.subj.preopAnat.(fields{i}).preproc);
            end

            % Run reorientation, cropping and bias field correction
            ea_anatpreprocess(options.subj.preopAnat.(fields{i}).preproc);

            % Preprocessing steps only for pre-op anchor image
            if i==1
                % Skip reslicing anchor image to 0.7^3 resolution when only pre-op images exist
                if isfield(options.subj, 'postopAnat')
                    ea_resliceanat(options.subj.preopAnat.(fields{i}).preproc);
                end
                % ea_acpcdetect(options.subj.preopAnat.(fields{i}).preproc);
            end

            preprocessing = 1;
        end
    end

    if preprocessing
        fprintf('\nPreprocessing finished.\n\n');
    end

    % BIDS FIX: For Lead-Connectome, check if we have full BIDS metadata
    % If options.subj exists but doesn't have AnchorModality, it's from ea_getptopts (Lead-Connectome mode)
    % If options.subj has AnchorModality, it's from BIDSFetcher (Lead-DBS mode)
    hasFullBIDS = isfield(options, 'subj') && isfield(options.subj, 'AnchorModality');

    if options.dolc && ~hasFullBIDS
        ea_cprintf('*Comments', '*** Lead-Connectome mode (direct file access) ***\n');
        ea_cprintf('Comments', 'Proceeding with connectomics pipeline (preprocessing will be done as needed)...\n');
        ea_perform_lc(options);
        return;
    end

    % Set primary template
    subjAnchor = regexprep(options.subj.AnchorModality, '[^\W_]+_', '');
    if ismember(subjAnchor, fieldnames(bids.spacedef.norm_mapping))
        options.primarytemplate = bids.spacedef.norm_mapping.(subjAnchor);
    else
        options.primarytemplate = bids.spacedef.misfit_template;
    end

    % Run AC/PC before creating the coregistered anchor image
    acpcDone = 0;

    % Check whether coregistration had already been completed BEFORE AC/PC
    coregExistedBeforeACPC = false;
    
    if ~isMiniset && isfield(options.subj, 'coreg') && ...
            isfield(options.subj.coreg, 'anat')
    
        % Existing PRE-OP coregistration results
      
        if isfield(options.subj.coreg.anat, 'preop')
    
            f = fieldnames(options.subj.coreg.anat.preop);
    
            % The anchor image itself is not evidence that another image
            % has actually been coregistered.
            f(strcmp(f, options.subj.AnchorModality)) = [];
    
            for k = 1:numel(f)
                if isfile(options.subj.coreg.anat.preop.(f{k}))
                    coregExistedBeforeACPC = true;
                    break
                end
            end
        end
    
        % Existing POST-OP coregistration results
        if ~coregExistedBeforeACPC && ...
                isfield(options.subj.coreg.anat, 'postop')
    
            f = fieldnames(options.subj.coreg.anat.postop);
    
            for k = 1:numel(f)
                if isfile(options.subj.coreg.anat.postop.(f{k}))
                    coregExistedBeforeACPC = true;
                    break
                end
            end
        end
    end
    
    if options.acpc.do
        acpcDone = ea_runacpc(options);
    end
    
    % Preserve the previous resize behavior, but do not run
    % ea_runacpc twice when both options are selected.
    if options.resize.do && ~options.acpc.do
        acpcDone = ea_runacpc(options);
    end


    if ~isMiniset && isfield(options.subj, 'preopAnat')
        anchorField = options.subj.AnchorModality;
    
        preprocAnchor = options.subj.preopAnat.(anchorField).preproc;
        coregAnchor = options.subj.preopAnat.(anchorField).coreg;
        anchorTransform = options.subj.coreg.transform.(anchorField);
    
        % If AC/PC was run, the existing coregistration anchor was built
        % from the old preprocessing T1 and must be regenerated.
    
        if acpcDone && coregExistedBeforeACPC
            warningMsg = sprintf([ ...
                'The preprocessing anchor was modified after coregistration had already been completed.\n\n' ...
                'Existing coregistration results may no longer be valid.\n' ...
                'Please rerun coregistration before continuing with downstream steps.']);
        
            ea_cprintf('CmdWinWarnings', ...
                '\nWARNING: The preprocessing anchor was modified after coregistration. Please rerun coregistration!\n\n');
        
            warndlg( ...
                warningMsg, ...
                'Rerun Coregistration');
        end

        if acpcDone
            if isfile(coregAnchor)
                ea_delete(coregAnchor);
            end
    
            ea_delete(anchorTransform);
        end

        % Build the coregistration anchor from the current preprocessing T1.
        doCoregNow = options.coregmr.do || options.coregct.do;
    
        if doCoregNow && ~isfile(coregAnchor)
            ea_precoreg( ...
                preprocAnchor, ...
                options.primarytemplate, ...
                coregAnchor, ...
                anchorTransform);
    
            % Check whether the new anchor image is readable.
            try
                load_nii(coregAnchor);
    
            catch
                ea_cprintf( ...
                    'CmdWinWarnings', ...
                    ['Anchor image was not properly pre-coregistered. ' ...
                     'Fallback to preproc image instead.\n']);
    
                if isfile(anchorTransform)
                    ea_delete(anchorTransform);
                end
    
                ea_mkdir(fileparts(coregAnchor));
                copyfile(preprocAnchor, coregAnchor);
            end
        end
    end
    
    coregDone = 0;

    if options.coregmr.do
        % Coregister pre-op MRIs to pre-op anchor image

        % If doing coregistration and there is DWI -> prepare all DWI sessions,
        % then export b0 and FA for each session before coregistration
        options = ea_getptopts(options.subj.subjDir, options);
        options = ea_prepare_dti_bids(options);
        dwiSessions = {};
        if isfield(options.subj, 'preproc') && isfield(options.subj.preproc, 'dwi') && ...
                isstruct(options.subj.preproc.dwi)
            dwiSessions = fieldnames(options.subj.preproc.dwi);
        end
        for ds = 1:numel(dwiSessions)
            sesOpts = ea_setdwisession(options, dwiSessions{ds});
            if isfile(fullfile(sesOpts.subj.subjDir, sesOpts.prefs.dti))
                if ~isfile(fullfile(sesOpts.subj.subjDir, sesOpts.prefs.b0))
                    try
                        ea_exportb0(sesOpts);
                    catch MEb0
                        warning('Lead-Connectome DWI preparation: automatic b0 export failed (%s). Proceeding with existing configuration.', MEb0.message);
                    end
                end
                if ~isfile(fullfile(sesOpts.subj.subjDir, sesOpts.prefs.fa))
                    try
                        ea_isolate_fa(sesOpts);
                    catch MEfa
                        warning('Lead-Connectome DWI preparation: FA export failed (%s). Proceeding.', MEfa.message);
                    end
                end
            end
        end

        % If doing coregistration and there is fMRI -> prepare all BOLD runs
        % and run SPM realignment to produce boldref before coregistration
        options = ea_prepare_fmri_bids(options);
        funcKeys = {};
        if isfield(options.subj, 'preproc') && isfield(options.subj.preproc, 'func') && ...
                isstruct(options.subj.preproc.func)
            funcKeys = fieldnames(options.subj.preproc.func);
        end
        for fk = 1:numel(funcKeys)
            funcOpts = ea_setfmrisession(options, funcKeys{fk});
            if isfile(fullfile(funcOpts.subj.subjDir, funcOpts.prefs.rest))
                if ~isfile(fullfile(funcOpts.subj.subjDir, funcOpts.prefs.rest_boldref)) || ...
                        ~isfile(fullfile(funcOpts.subj.subjDir, funcOpts.prefs.rest_realigned))
                    try
                        ea_realign_fmri(funcOpts);
                    catch MEfmri
                        warning('Lead-Connectome fMRI preparation: automatic realignment / boldref export failed (%s): %s', funcKeys{fk}, MEfmri.message);
                    end
                end
            end
        end

        % Coregister all pre-op MRIs, DWI b0s, and fMRI boldrefs to anchor
        coregDone = ea_coregpreopmr(options);

        % Ensure FA in anchor space is up to date for every DWI session
        for ds = 1:numel(dwiSessions)
            sesOpts = ea_setdwisession(options, dwiSessions{ds});
            if isfile(fullfile(sesOpts.subj.subjDir, sesOpts.prefs.dti))
                try
                    ea_ensure_fa_and_fa2anat(sesOpts);
                catch MEfa
                    warning('Lead-Connectome: FA creation / FA->anat coregistration failed (%s): %s', dwiSessions{ds}, MEfa.message);
                end
            end
        end
    end


    if strcmp(options.subj.postopModality, 'MRI') && options.coregmr.do
        % Coregister post-op MRI to pre-op MRI
        coregDone = ea_coregpostopmr(options) || coregDone;
    end

    if strcmp(options.subj.postopModality, 'CT') && options.coregct.do
        % Coregister post-op CT to pre-op MRI
        coregDone = ea_coregpostopct(options) || coregDone;
    end

    if coregDone
        % Generate checkreg figures for coregistration
        ea_gencheckregfigs(options, 'coreg');
    end

    if options.normalize.do

        normlock = ea_reglocked(options, options.subj.preopAnat.(options.subj.AnchorModality).norm);

        if contains(options.normalize.method, 'apply')
            doit = true;
        elseif normlock == 1 % Both pre-op images coreg and norm were approved.
            doit = false;
        elseif normlock == 0.5 % Pre-op images coreg changed, rerun when using multispectral norm method.
            doit = contains(options.normalize.method, {'ANTs', 'SPM12'});
        else
            doit = true;
        end

        if doit
            ea_normalize(options);
            ea_gencheckregfigs(options, 'norm');
        end
    end

    if options.scrf.do
        if ~ea_reglocked(options, options.subj.brainshift.anat.scrf) || options.overwriteapproved
            options.autobrainshift = 1;
            ea_subcorticalrefine(options);
            options = rmfield(options,'autobrainshift');
        end
    end

    if isfield(options,'gencheckreg') % Exception when calling from the Tools menu.
        if options.gencheckreg
            ea_gencheckregfigs(options); % generate checkreg figures
        end
    end

    if options.checkreg
        hasScopedCheckreg = isfield(options, 'checkreganat') || ...
            isfield(options, 'checkregdmri') || isfield(options, 'checkregfmri');
        doCheckregAnat = ~hasScopedCheckreg || (isfield(options, 'checkreganat') && options.checkreganat);
        doCheckregDmri = isfield(options, 'checkregdmri') && options.checkregdmri;
        doCheckregFmri = isfield(options, 'checkregfmri') && options.checkregfmri;

        % Refresh options when dMRI/fMRI checkreg is requested so all DWI/fMRI sessions are populated
        if doCheckregDmri || doCheckregFmri
            options = ea_getptopts(options.subj.subjDir, options);
        end

        % Export checkreg figures
        if (doCheckregAnat || doCheckregDmri || doCheckregFmri) && ...
                isempty(ea_regexpdir([options.subj.coregDir, filesep, 'checkreg'], '^(?!\.).*\.png$'))
            ea_gencheckregfigs(options, 'coreg');
        end

        if doCheckregAnat && isempty(ea_regexpdir([options.subj.normDir, filesep, 'checkreg'], '^(?!\.).*\.png$'))
            ea_gencheckregfigs(options, 'norm');
        end

        ea_checkreg(options);
        drawnow; % Prevents the figure from changing the name with multiple subjects

        e=evalin('base', 'checkregempty');
        evalin('base',' clear checkregempty');

        if doCheckregAnat && e && ~ea_reglocked(options, options.subj.brainshift.anat.scrf) ...
                && isfile(options.subj.brainshift.transform.instore)
            ea_subcorticalrefine(options);
        end
    end

    if options.normalize.refine
        ea_runwarpdrive(options);
    end

    if options.doreconstruction
        wasnative = options.native;
        poptions = ea_checkmanapproved(options);
        ea_mkdir(options.subj.reconDir);
        if ~isempty(poptions.sides)
            if numel(options.uipatdirs) > 1
                % Override recon method in multiple patients case
                options.reconmethod = options.prefs.reco.method.(options.subj.postopModality);
            end
            switch options.reconmethod
                case 'Refined TRAC/CORE' % refined TRAC/CORE
                    [coords_mm,trajectory,markers]=ea_runtraccore(poptions);
                    options.native = 0; % Output in template space
                    options.hybridsave=1; % save output of TRAC/CORE before progressing
                    options.elside=options.sides(1);
                    elmodel=options.elmodel;
                    ea_save_reconstruction(coords_mm,trajectory,markers,elmodel,0,options);
                    [coords_mm,trajectory,markers] = ea_refinecoords(poptions); % experimental fiducial marker refine method
                    options.native = 1;

                case 'TRAC/CORE (Horn 2015)' % TRAC/CORE
                    [coords_mm,trajectory,markers]=ea_runtraccore(poptions);
                    options.native=0;

                case 'PaCER (Husch 2017)' % PaCER
                    try
                        [coords_mm,trajectory,markers]=ea_runpacer(poptions);
                        options.native=1;
                    catch e % revert to TRAC/CORE
                        warning('PaCER or the LeadDBS Wrapper for PaCER failed with the following error:');
                        disp(['Identifier: ' e.identifier]);
                        disp(['Message: ' e.message]);
                        disp(['In: ' e.stack(1).file]);
                        disp(['Method: ' e.stack(1).name]);
                        disp(['Line: ' num2str(e.stack(1).line)]);
                        disp('Please check your input data carefully.');
                        disp('If the error persists, please consider a bug report at <a href="https://github.com/adhusch/PaCER/issues">https://github.com/adhusch/PaCER/issues</a>.');
                        ea_error('PaCER failed. Potentially try running the TRAC/CORE Algorithm or a fully manual pre-reconstruction.');
                    end

                case 'Manual' % Manual
                    [coords_mm,trajectory,markers]=ea_runmanual(poptions);
                    options.native=1;

                case 'Slicer (Manual)' % Manually mark lead head/tail in Slicer 3D
                    [coords_mm,trajectory,markers]=ea_runmanualslicer(poptions);
                    options.native=1;
                case 'LeGUI (Davis 2021)'
                    ea_runlegui(poptions);
            end
            options.hybridsave=1;
            options.elside=options.sides(1);
            elmodel=options.elmodel;
            if ~isequal(options.reconmethod, 'LeGUI (Davis 2021)')
                ea_save_reconstruction(coords_mm,trajectory,markers,elmodel,0,options);
            end
            if isfield(options,'hybridsave')
                options=rmfield(options,'hybridsave');
            end
        end
        options.native=wasnative; % restore original setting.
    end

    if options.refinelocalization
        poptions=ea_checkmanapproved(options);
        if ~isempty(poptions.sides)
            mcfig=figure('name',[options.subj.subjId,': Electrode Reconstruction'],'numbertitle','off');
            mcfig.WindowState = 'maximized';
            options.elside=options.sides(1);
            ea_manualreconstruction(mcfig,options.subj.subjId,options);
        end
    end

    if options.ecog.extractsurface.do
        switch options.ecog.extractsurface.method
            case 1 % CAT 12
                hastb=ea_hastoolbox('cat');
                if ~hastb
                    ea_error('CAT12 needs to be installed to the SPM toolbox directory');
                end
                ea_cat_seg(options);
            case 2 % FS
                if exist([options.subj.freesurferDir,filesep,'sub-',options.subj.subjId,filesep],'dir')
                    if options.overwriteapproved
                        % for now still ask user to confirm recalculation
                        % since fs takes so long.
                        answ=questdlg('Existing FreeSurfer output folder found. Are you sure you want to recalculate results & overwrite?', ...
                            'FreeSurfer output found','Recalculate & Overwrite','Skip','Skip');

                        switch lower(answ)
                            case 'recalculate & overwrite'
                                ea_runfreesurfer(options)
                        end
                    end
                else
                    ea_runfreesurfer(options);
                end
        end
    end

    if options.dolc % perform lead connectome subroutine..
        % Ensure lc options exist (GUI → options mapping)
        if ~isfield(options, 'lc') || isempty(options.lc)
            if isfield(options, 'leadfigure') && ~isempty(options.leadfigure)
                options.lc = ea_initlcopts(options.leadfigure);
            else
                options.lc = ea_initlcopts([]);
            end
        end

        % Commented code that registers and normalizes data to LC - we that
        % assume user knows that should do it before running LC pipeline
        %
        % If at least one *structural* Lead-Connectome option is enabled,
        % prepare DWI data (copy from rawdata, set prefs, export b0) before
        % entering the main Lead-Connectome routine. This mirrors the
        % intended "old" pipeline behaviour but integrates it cleanly into
        % the main GUI.
        % try
        %     doStrucLC = false;
        %     if isfield(options, 'lc') && isfield(options.lc, 'struc')
        %         s = options.lc.struc;
        %         if (isfield(s, 'ft') && isfield(s.ft, 'do') && s.ft.do) || ...
        %            (isfield(s, 'ft') && isfield(s.ft, 'normalize') && s.ft.normalize) || ...
        %            (isfield(s, 'compute_CM') && s.compute_CM) || ...
        %            (isfield(s, 'compute_GM') && s.compute_GM)
        %             doStrucLC = true;
        %         end
        %     end
        %
        %     if doStrucLC
        %         directory = [options.root, options.patientname, filesep];
        %
        %         % For BIDS-style datasets in derivatives/leaddbs, copy DWI
        %         % from rawdata into preprocessing/dwi and set prefs.*.
        %         if contains(directory, 'derivatives') || contains(directory, 'leaddbs')
        %             options = ea_prepare_dti_bids(options);
        %         end
        %
        %         % Ensure a b0 image exists at options.prefs.b0 (or its BIDS
        %         % variant) before fiber tracking / normalization. This will
        %         % create preprocessing/dwi/*_b0.nii if it is still missing.
        %         try
        %             ea_exportb0(options);
        %         catch MEb0
        %             warning('Lead-Connectome DWI preparation: automatic b0 export failed (%s). Proceeding with existing configuration.', MEb0.message);
        %         end
        %
        %         % Ensure that a B0->T1 coregistration transform exists so
        %         % that warped parcellations (b0wAtlas) and fiber
        %         % normalization share a consistent affine relationship
        %         % between diffusion space and anatomy.
        %         try
        %             options = ea_ensure_b0_coreg(options);
        %         catch MEcoreg
        %             warning('Lead-Connectome DWI preparation: automatic B0->T1 coreg failed (%s). Proceeding with existing configuration.', MEcoreg.message);
        %         end
        %
        %         % Create FA from DWI and FA coregistered to anat in coregistration/anat
        %         try
        %             options = ea_ensure_fa_and_fa2anat(options);
        %         catch MEfa
        %             warning('Lead-Connectome: FA creation / FA->anat coregistration failed (%s). Proceeding.', MEfa.message);
        %         end
        %     end
        % catch MEprep
        %     warning('Lead-Connectome DWI preparation step failed (%s). Continuing with existing options.', MEprep.message);
        % end

        % Now run the main Lead-Connectome routine (structural + functional)
        ea_perform_lc(options);
    end

    if ~options.refinelocalization && (options.d2.write || options.d3.write)
        if options.atl.genpt % generate patient specific atlas set
            ea_ptspecific_atl(options);
        end

        ea_write(options)
    end
else
    ea_write(options)
end


function options = ea_checkmanapproved(options)
if ~options.overwriteapproved && isfile(options.subj.recon.recon) % only re-open not manually approved reconstructions.
    load(options.subj.recon.recon, 'reco');
    to_delete = find([reco.props.manually_corrected]);
    [~,idx] = ismember(to_delete, options.sides);
    options.sides(idx) = []; % do not re-reconstruct the ones already approved.
end


function di=ea_sortbytes(di)
if isempty(di)
    return
end

for d=1:length(di)
    bytesc(d)=di(d).bytes;
end

[~,order]=sort(bytesc,'ascend');
di=di(order);
